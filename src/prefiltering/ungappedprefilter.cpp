//
// Created by Martin Steinegger on 17.09.18.
//

#include "DistanceCalculator.h"
#include "Util.h"
#include "Parameters.h"
#include "Matcher.h"
#include "Debug.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "QueryMatcher.h"
#include "NucleotideMatrix.h"
#include "FastSort.h"
#include "SubstitutionMatrixProfileStates.h"
#include "IndexReader.h"
#include "QueryMatcherTaxonomyHook.h"
#include "UngappedAligner.h"
#include "Masker.h"
#include "FileUtil.h"
#include "Prefiltering.h"

#include <fcntl.h>
#include <sys/mman.h>
#include <chrono>
#include <thread>

#ifdef OPENMP
#include <omp.h>
#endif
// #define HAVE_CUDA 1
#ifdef HAVE_CUDA
#include "GpuUtil.h"
#include "Alignment.h"
#include <signal.h>
#endif

// Aux channel scores per query position (auxStates x L): from the query's aux-channel profile if given,
// otherwise from the query's aux sequence. Returns false if the profile does not match the query.
static bool fillAuxTable(std::vector<int8_t> &table, int auxStates, const Sequence &qSeq, DBKeyType queryKey,
                         BaseMatrix *subMatAux, DBReader<DBKeyType> *qAuxProfileDbr, Sequence *seqAux, unsigned int thread_idx) {
    table.assign((size_t)auxStates * qSeq.L, 0);
    if (qAuxProfileDbr != NULL) {
        const size_t idAux = qAuxProfileDbr->getId(queryKey);
        if (idAux == DB_ENTRY_NOT_FOUND) {
            return false;
        }
        seqAux->mapSequence(idAux, queryKey, qAuxProfileDbr->getData(idAux, thread_idx), qAuxProfileDbr->getSeqLen(idAux));
        if (seqAux->L != qSeq.L) {
            return false;
        }
        memcpy(table.data(), seqAux->getAlignmentProfile(), table.size());
        return true;
    }
    for (int j = 0; j < auxStates; ++j) {
        for (int i = 0; i < qSeq.L; ++i) {
            table[(size_t)j * qSeq.L + i] = subMatAux->subMatrix[j][qSeq.numSequenceAux[i]];
        }
    }
    return true;
}

#ifdef HAVE_CUDA

static const int MARV_MAX_MASK_THRESHOLD = 16;

volatile sig_atomic_t keepRunningClient = 1;
void intHandlerClient(int) {
    keepRunningClient = 0;
}

void runFilterOnGpu(Parameters & par, BaseMatrix * subMat, BaseMatrix * subMatAux,
                    DBReader<DBKeyType> * qdbr, DBReader<DBKeyType> * tdbr, DBReader<DBKeyType> * qAuxProfileDbr,
                    bool sameDB, DBWriter & resultWriter, EvalueComputation * evaluer,
                    QueryMatcherTaxonomyHook *taxonomyHook){
    Debug::Progress progress(qdbr->getSize());
    const int querySeqType = qdbr->getDbtype();
    const size_t qMaxSeqLen = qdbr->getMaxSeqLen();
    Sequence qSeq(qMaxSeqLen, querySeqType, subMat, 0, false, par.compBiasCorrection);

#ifdef HAVE_METAL
    if (par.prefMode == Parameters::PREF_MODE_UNGAPPED_AND_GAPPED) {
        Debug(Debug::ERROR) << "Ungapped and gapped prefilter mode is not supported with Metal\n";
        EXIT(EXIT_FAILURE);
    }
#endif
    const bool gapped = par.prefMode == Parameters::PREF_MODE_UNGAPPED_AND_GAPPED;
    // A packed two-alphabet DB is scanned with the primary alphabet, the top AUX_RESCORE_TOP_N hits get the aux channel
    const bool packedTarget =
        (DBReader<DBKeyType>::getExtendedDbtype(tdbr->getDbtype()) & Parameters::DBTYPE_EXTENDED_AUX_SEQ) != 0;
    if (packedTarget && gapped) {
        Debug(Debug::ERROR) << "--prefilter-mode " << par.prefMode << " is not supported for packed two-alphabet databases\n";
        EXIT(EXIT_FAILURE);
    }
    if (packedTarget && (par.maskNrepeats < 1 || par.maskNrepeats + 1 > MARV_MAX_MASK_THRESHOLD)) {
        Debug(Debug::ERROR) << "--mask-n-repeat must be between 1 and " << (MARV_MAX_MASK_THRESHOLD - 1)
                            << " for the GPU prefilter on packed two-alphabet databases\n";
        EXIT(EXIT_FAILURE);
    }
    const Sequence::SeqAuxInfo *auxInfo = Sequence::getAuxInfo(tdbr->getDbtype());
    const int auxStates = GPUSharedMemory::AUX_PROFILE_ROWS;
    if (packedTarget && auxInfo != NULL && auxInfo->auxAlphabetSize != (unsigned int) auxStates) {
        Debug(Debug::ERROR) << "The GPU prefilter supports packed two-alphabet databases with " << auxStates
                            << " aux states only, not " << auxInfo->auxAlphabetSize << "\n";
        EXIT(EXIT_FAILURE);
    }
    const bool haveAuxQuery =
        packedTarget && (subMatAux != NULL) && (qSeq.numSequenceAux != NULL || qAuxProfileDbr != NULL);
    if (packedTarget && subMatAux != NULL && haveAuxQuery == false) {
        Debug(Debug::WARNING) << "GPU prefilter scores the primary alphabet only: the query DB has no aux channel\n";
    }
    // a packed DB is searched in batches, so keep the per-query result list no larger than the DB
    const size_t topN = haveAuxQuery ? std::min(tdbr->getSize(), (size_t) Sequence::AUX_RESCORE_TOP_N)
                                     : (packedTarget ? std::min(tdbr->getSize(), par.maxResListLen) : par.maxResListLen);
    Sequence *seqAux = (qAuxProfileDbr != NULL)
        ? new Sequence(qAuxProfileDbr->getMaxSeqLen(), Parameters::DBTYPE_HMM_PROFILE, subMatAux, 0, false, false, false)
        : NULL;
    const unsigned char xPrimary = subMat->aa2num[static_cast<int>('X')];
    const int maskThreshold = par.maskNrepeats + 1;
    // packed DBs are searched in batches of queries, which is faster on large DBs
    const size_t batchMax = (packedTarget && par.gpuServer == 0) ? 32 : 1;
    std::vector<std::vector<int8_t> > batchProfile(batchMax), batchProfileAux(batchMax);
    std::vector<int8_t*> batchPssm, batchPssmAux;
    std::vector<int> batchLen;
    std::vector<DBKeyType> batchKey;
    std::vector<Marv::Result> batchResults(batchMax * topN, Marv::Result(0, 0, -1, -1));
    std::vector<hit_t> shortResults;
    std::vector<Matcher::result_t> resultsAln;

    size_t profileBufferLength = qMaxSeqLen + 1;
    int8_t* profile = NULL;
    if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_HMM_PROFILE) == false) {
        profile = (int8_t*)malloc(subMat->alphabetSize * profileBufferLength * sizeof(int8_t));
    }

    std::string resultBuffer;
    resultBuffer.reserve(262144);
    char buffer[1024+32768];

    size_t compBufferSize = (qMaxSeqLen + 1) * sizeof(float);
    float *compositionBias = NULL;
    if (par.compBiasCorrection == true) {
        compositionBias = (float*)malloc(compBufferSize);
        memset(compositionBias, 0, compBufferSize);
    }

    std::string hash = "";
    if (par.gpuServer != 0) {
        hash = GPUSharedMemory::getShmHash(par.db2);
        std::string path = "/dev/shm/" + hash;
        // Debug(Debug::WARNING) << path << "\n";
        int waitTimeout = par.gpuServerWaitTimeout;
        std::chrono::steady_clock::time_point startTime = std::chrono::steady_clock::now();
        bool statusPrinted = false;
        while (true) {
            size_t shmSize = FileUtil::getFileSize(path);
            // server is ready once the shm file exists and is not 0 byte large
            if (shmSize != (size_t)-1 && shmSize > 0) {
                break;
            }

            if (waitTimeout == 0) {
                Debug(Debug::ERROR) 
                    << "gpuserver for database " << par.db2 << " not found.\n"
                    #ifdef HAVE_HIP
                    << "Please start gpuserver with the same HIP_VISIBLE_DEVICES\n";
                    #else
                    << "Please start gpuserver with the same CUDA_VISIBLE_DEVICES\n";
                    #endif
                EXIT(EXIT_FAILURE);
            }

            if (waitTimeout > 0) {
                if (statusPrinted == false) {
                    Debug(Debug::WARNING) << "Waiting for `gpuserver`\n";
                    statusPrinted = true;
                } else {
                    Debug(Debug::WARNING) << ".";
                }
                std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
                auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - startTime).count();
                if (elapsed >= waitTimeout) {
                    Debug(Debug::ERROR)
                        << "\ngpuserver for database " << par.db2 << " not found after " << elapsed <<  "seconds.\n"
                        #ifdef HAVE_HIP
                        << "Please start gpuserver with the same HIP_VISIBLE_DEVICES\n";
                        #else
                        << "Please start gpuserver with the same CUDA_VISIBLE_DEVICES\n";
                        #endif
                    EXIT(EXIT_FAILURE);
                }
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(500));
        }
        if (waitTimeout > 0 && statusPrinted) {
            Debug(Debug::INFO) << "\n";
        }
    }

    size_t* offsetData = NULL;
    int32_t* lengthData = NULL;
    std::vector<size_t> offsets;
    std::vector<int32_t> lengths;
    GPUSharedMemory* layout = NULL;
    if (hash.empty()) {
        offsets.reserve(tdbr->getSize() + 1);
        lengths.reserve(tdbr->getSize());
        for (size_t id = 0; id < tdbr->getSize(); id++) {
            offsets.emplace_back(tdbr->getIndex()[id].offset);
            lengths.emplace_back(tdbr->getIndex()[id].length - 2);
        }
        offsets.emplace_back(offsets.back() + lengths.back());
        offsetData = offsets.data();
        lengthData = lengths.data();
    } else {
        layout = GPUSharedMemory::openSharedMemory(hash);
        if (layout->packedDb != packedTarget) {
            Debug(Debug::ERROR) << "gpuserver for database " << par.db2 << " was started for a "
                                << (layout->packedDb ? "packed two-alphabet" : "single-alphabet") << " database\n";
            EXIT(EXIT_FAILURE);
        }
        if (packedTarget && topN > layout->maxResListLen) {
            Debug(Debug::ERROR) << "gpuserver for database " << par.db2 << " returns at most " << layout->maxResListLen
                                << " hits per query, but " << topN << " are needed. Restart gpuserver with --max-seqs " << topN << "\n";
            EXIT(EXIT_FAILURE);
        }
    }

    const bool serverMode = par.gpuServer;
    Marv* marv = NULL;
    if (serverMode == 0) {
       if (offsetData == NULL || lengthData == NULL) {
           Debug(Debug::ERROR) << "Invalid GPU database\n";
           EXIT(EXIT_FAILURE);
       }
        marv = new Marv(tdbr->getSize(), subMat->alphabetSize);
        void* h = marv->loadDb(
            tdbr->getDataForFile(0), offsetData, lengthData, tdbr->getDataSizeForFile(0)
        );
        marv->setDb(h);
    } else if (layout == NULL) {
       Debug(Debug::ERROR) << "No GPU server shared memory connection\n";
       EXIT(EXIT_FAILURE);
    } else {
        struct sigaction act;
        // Set up the handler for SIGINT and SIGTERM
        memset(&act, 0, sizeof(act));
        act.sa_handler = intHandlerClient;
        sigaction(SIGINT, &act, NULL);
        sigaction(SIGTERM, &act, NULL);
    }

    // marv.prefetch();
    for (size_t id = 0; id < qdbr->getSize(); id++) {
        if (!keepRunningClient) {
            break;
        }
        DBKeyType queryKey = qdbr->getDbKey(id);
        unsigned int querySeqLen = qdbr->getSeqLen(id);
        char *querySeqData = qdbr->getData(id, 0);
        qSeq.mapSequence(id, queryKey, querySeqData, querySeqLen);
        if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_HMM_PROFILE)) {
            profile = qSeq.profile_for_alignment;
        } else {
            if ((size_t)qSeq.L >= profileBufferLength) {
                profileBufferLength = (size_t)qSeq.L * 1.5;
                profile = (int8_t*)realloc(profile, subMat->alphabetSize * profileBufferLength * sizeof(int8_t));
            }
            if (compositionBias != NULL) {
                if ((size_t)qSeq.L * sizeof(float) >= compBufferSize) {
                    compBufferSize = (size_t)qSeq.L * 1.5 * sizeof(float);
                    compositionBias = (float*)realloc(compositionBias, compBufferSize);
                    // memset(compositionBias, 0, compBufferSize);
                }
                SubstitutionMatrix::calcLocalAaBiasCorrection(subMat, qSeq.numSequence, qSeq.L, compositionBias, par.compBiasCorrectionScale);
            }
            for (size_t j = 0; j < (size_t)subMat->alphabetSize; ++j) {
                for (size_t i = 0; i < (size_t)qSeq.L; ++i) {
                    short bias = 0;
                    if (compositionBias != NULL) {
                        bias = static_cast<short>((compositionBias[i] < 0.0) ? (compositionBias[i] - 0.5) : (compositionBias[i] + 0.5));
                    }
                    profile[j * qSeq.L  + i] = subMat->subMatrix[j][qSeq.numSequence[i]] + bias;
                }
            }
        }
        batchKey.emplace_back(queryKey);
        batchLen.emplace_back(qSeq.L);
        if (packedTarget) {
            const size_t slot = batchKey.size() - 1;
            std::vector<int8_t> &profileAux = batchProfileAux[slot];
            if (haveAuxQuery && fillAuxTable(profileAux, auxStates, qSeq, queryKey, subMatAux, qAuxProfileDbr, seqAux, 0) == false) {
                Debug(Debug::WARNING) << "No matching aux-channel profile for query " << queryKey
                                      << "; scoring its aux channel as 0\n";
            } else if (haveAuxQuery == false) {
                profileAux.assign((size_t)auxStates * qSeq.L, 0);
            }
            batchProfile[slot].assign(profile, profile + (size_t)subMat->alphabetSize * qSeq.L);
            batchPssm.emplace_back(batchProfile[slot].data());
            batchPssmAux.emplace_back(profileAux.data());
        }
        if (batchKey.size() < batchMax && id + 1 < qdbr->getSize()) {
            continue;
        }
        std::vector<Marv::Stats> batchStats(batchKey.size());
        if (serverMode == 0 && packedTarget) {
            batchStats = marv->search_scoreOnly_foldseek(batchResults.data(), batchLen, batchPssm, batchPssmAux, (int)topN,
                                                         true, true, (char)xPrimary, maskThreshold);
        } else if (serverMode == 0) {
            batchStats[0] = marvSearch(*marv, gapped, reinterpret_cast<const char *>(qSeq.numSequence), qSeq.L, profile,
                                       par.maxResListLen, batchResults.data());
        } else {
            if (static_cast<size_t>(qSeq.L) > layout->maxSeqLen) {
                Debug(Debug::ERROR) << "Query sequence length (" << qSeq.L << ") exceeds GPU server --max-seq-len (" << layout->maxSeqLen << ")\n";
                EXIT(EXIT_FAILURE);
            }
            bool claimed = false;
            while (!claimed) {
                if (layout->serverExit.load(std::memory_order_acquire) == true) {
                    // server has shut down
                    Debug(Debug::ERROR) << "GPU server has unexpectedly shut down\n";
                    EXIT(EXIT_FAILURE);
                }
                if (keepRunningClient == false) {
                    EXIT(EXIT_FAILURE);
                }

                int expected = GPUSharedMemory::IDLE;
                int desired = GPUSharedMemory::RESERVED;
                if (layout->state.compare_exchange_strong(expected, desired, std::memory_order_acq_rel)) {
                    // Debug(Debug::ERROR) << "switch to reserved\n";
                    claimed = true;
                    memcpy(layout->getQueryPtr(), qSeq.numSequence, qSeq.L);
                    memcpy(layout->getProfilePtr(), profile, subMat->alphabetSize * qSeq.L);
                    if (packedTarget) {
                        memcpy(layout->getProfileAuxPtr(), batchPssmAux[0], auxStates * qSeq.L);
                        layout->topNSize = (int)topN;
                        layout->maskLetter = (char)xPrimary;
                        layout->maskThreshold = maskThreshold;
                    }
                    layout->queryLen = qSeq.L;
                    std::atomic_thread_fence(std::memory_order_release);
                    // Debug(Debug::ERROR) << "switch to ready\n";
                    layout->state.store(GPUSharedMemory::READY, std::memory_order_release);

                    while (true) {
                        if (layout->serverExit.load(std::memory_order_acquire) == true) {
                            Debug(Debug::ERROR) << "GPU server has unexpectedly shut down\n";
                            EXIT(EXIT_FAILURE);
                        }

                        if (layout->state.load(std::memory_order_acquire) == GPUSharedMemory::DONE) {
                            break;
                        } else {
                            std::this_thread::yield();
                        }
                    }

                    std::atomic_thread_fence(std::memory_order_acquire);
                    memcpy(batchResults.data(), layout->getResultsPtr(), layout->resultLen * sizeof(Marv::Result));
                    batchStats[0].results = layout->resultLen;
                    // Debug(Debug::ERROR) << "switch to idle\n";
                    layout->state.store(GPUSharedMemory::IDLE, std::memory_order_release);
                    if (keepRunningClient == false) {
                        EXIT(EXIT_FAILURE);
                    }
                } else {
                    std::this_thread::yield();
                }
            }
        }
        if (keepRunningClient == false) {
            EXIT(EXIT_FAILURE);
        }

        for (size_t slot = 0; slot < batchKey.size(); slot++) {
            queryKey = batchKey[slot];
            const Marv::Result *results = batchResults.data() + slot * topN;
            const Marv::Stats &stats = batchStats[slot];
            for(size_t i = 0; i < stats.results; i++){
                DBKeyType targetKey = tdbr->getDbKey(results[i].id);
                int score = results[i].score;
                if(taxonomyHook != NULL){
                    TaxID currTax = taxonomyHook->taxonomyMapping->lookup(targetKey);
                    if (taxonomyHook->expression[0]->isAncestor(currTax) == false) {
                        continue;
                    }
                }
                // check if evalThr != inf
                // double evalue = 0.0;
                // if (par.evalThr < std::numeric_limits<double>::max()) {
                //     evalue = evaluer->computeEvalue(score, qSeq.L);
                // }
                // bool hasEvalue = (evalue <= par.evalThr);
                bool hasDiagScore = (score > par.minDiagScoreThr);

                const bool isIdentity = (queryKey == targetKey && (par.includeIdentity || sameDB))? true : false;
                // --filter-hits
                if (isIdentity || hasDiagScore) {
                    if(par.prefMode == Parameters::PREF_MODE_UNGAPPED_AND_GAPPED){
                        Matcher::result_t res;
                        res.dbKey = targetKey;
                        res.eval = evaluer->computeEvalue(score, batchLen[slot]);
                        res.dbEndPos = results[i].dbEndPos;
                        res.dbLen = tdbr->getSeqLen(results[i].id);
                        res.qEndPos =  results[i].qEndPos;
                        res.qLen = batchLen[slot];
                        unsigned int qAlnLen = std::max(static_cast<unsigned int>(res.qEndPos), static_cast<unsigned int>(1));
                        unsigned int dbAlnLen = std::max(static_cast<unsigned int>(res.dbEndPos), static_cast<unsigned int>(1));
                        //seqId = (alignment.score1 / static_cast<float>(std::max(dbAlnLen, qAlnLen)))  * 0.1656 + 0.1141;
                        res.seqId = Matcher::estimateSeqIdByScorePerCol(score, qAlnLen, dbAlnLen);
                        res.qcov = SmithWaterman::computeCov(0, res.qEndPos, res.qLen );
                        res.dbcov = SmithWaterman::computeCov(0, res.dbEndPos, res.dbLen );
                        res.score = evaluer->computeBitScore(score);
                        if(Alignment::checkCriteria(res, isIdentity, par.evalThr,  par.seqIdThr,  par.alnLenThr,  par.covMode,  par.covThr)){
                            resultsAln.emplace_back(res);
                        }
                    } else {
                        hit_t hit;
                        hit.seqId = targetKey;
                        hit.prefScore = score;
                        hit.diagonal = 0;
                        shortResults.emplace_back(hit);
                    }
                }
            }
            if(par.prefMode == Parameters::PREF_MODE_UNGAPPED_AND_GAPPED) {
                SORT_PARALLEL(resultsAln.begin(), resultsAln.end(), Matcher::compareHits);
                size_t maxSeqs = std::min(par.maxResListLen, resultsAln.size());
                for (size_t i = 0; i < maxSeqs; ++i) {
                    size_t len = Matcher::resultToBuffer(buffer, resultsAln[i], false);
                    resultBuffer.append(buffer, len);
                }
            }else{
                SORT_PARALLEL(shortResults.begin(), shortResults.end(), hit_t::compareHitsByScoreAndId);
                size_t maxSeqs = std::min(par.maxResListLen, shortResults.size());
                for (size_t i = 0; i < maxSeqs; ++i) {
                    size_t len = QueryMatcher::prefilterHitToBuffer(buffer, shortResults[i]);
                    resultBuffer.append(buffer, len);
                }
            }

            resultWriter.writeData(resultBuffer.c_str(), resultBuffer.length(), queryKey, 0);
            resultBuffer.clear();
            shortResults.clear();
            resultsAln.clear();
            progress.updateProgress();
        }
        batchKey.clear();
        batchLen.clear();
        batchPssm.clear();
        batchPssmAux.clear();
    }
    delete seqAux;
    if (marv != NULL) {
        delete marv;
    } else {
        GPUSharedMemory::unmap(layout);
    }

    if (compositionBias != NULL) {
        free(compositionBias);
    }
    if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_HMM_PROFILE) == false) {
        free(profile);
    }
}
#endif

static int scoreAuxOnDiagonal(const std::vector<int8_t> &auxTable, int auxStates, int qLen,
                              const unsigned char *tAux, int tLen, int diagonal) {
    if (qLen <= 0 || tLen <= 0) {
        return 0;
    }
    int q = (diagonal > 0) ? diagonal : 0;
    int s = (diagonal < 0) ? -diagonal : 0;
    if (q >= qLen || s >= tLen) {
        return 0;
    }
    const int cells = std::min(qLen - q, tLen - s);
    int segScore = 0;
    int maxAux = 0;
    for (int k = 0; k < cells; k++) {
        const unsigned char state = tAux[s + k];
        segScore += (state < auxStates) ? auxTable[(size_t)state * qLen + (q + k)] : 0;
        if (segScore < 0) {
            segScore = 0;
        }
        if (segScore > maxAux) {
            maxAux = segScore;
        }
    }
    return maxAux;
}

void runFilterOnCpu(Parameters & par, BaseMatrix * subMat, BaseMatrix * subMatAux, int8_t * tinySubMat,
                    DBReader<DBKeyType> * qdbr, DBReader<DBKeyType> * tdbr, DBReader<DBKeyType> * qAuxProfileDbr,
                    SequenceLookup * sequenceLookup, bool sameDB, DBWriter & resultWriter, EvalueComputation * evaluer,
                    QueryMatcherTaxonomyHook *taxonomyHook, int alignmentMode){
    std::vector<hit_t> shortResults;
    shortResults.reserve(tdbr->getSize()/2);
    Debug::Progress progress(qdbr->getSize());
    const int targetSeqType = tdbr->getDbtype();
    const int querySeqType = qdbr->getDbtype();
    // Score the primary alphabet over every target, keep the top AUX_RESCORE_TOP_N, add the aux
    // channel to those on their best primary diagonal, re-rank, then truncate to --max-seqs.
    // Only the top N can gain the aux term, so N is what decides how far down the primary
    // ranking the aux channel is still able to promote a hit.
    // The target DB must be packed and aux scoring on, and the *query* must carry the aux
    // channel too, or for profile queries come with an aux-channel profile.
    const bool queryHasAux = (Sequence::getAuxInfo(querySeqType) != NULL)
                             && (Sequence::getAuxInfo(querySeqType)->auxRemap != NULL);
    const Sequence::SeqAuxInfo *auxInfoTarget = Sequence::getAuxInfo(targetSeqType);
    const bool targetHasAux = (auxInfoTarget != NULL) && (auxInfoTarget->auxRemap != NULL);
    const int auxStates = targetHasAux ? (int) auxInfoTarget->auxAlphabetSize : 0;
    const bool isProfileQuery = Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_HMM_PROFILE);
    const bool useAux = (subMatAux != NULL) && targetHasAux && (alignmentMode == 0)
                         && (isProfileQuery ? (qAuxProfileDbr != NULL) : queryHasAux);
    if (subMatAux != NULL && useAux == false) {
        Debug(Debug::INFO) << "aux channel unavailable on the CPU ungapped prefilter "
                           << "(needs the query's aux channel or its aux-channel profile, and --alignment-mode 0); "
                           << "scoring the primary alphabet only\n";
    }

    const size_t topNAux = useAux ? Sequence::AUX_RESCORE_TOP_N : 0;
    size_t rescoreCount = 0;
#ifdef OPENMP
    omp_set_nested(1);
#endif
    if (alignmentMode == 0) {
        Debug(Debug::INFO) << "SIMD architecture: " << UngappedAligner::simdArchitecture() << "\n";
    }

#pragma omp parallel
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = (unsigned int) omp_get_thread_num();
#endif
        char buffer[1024+32768];
        std::vector<hit_t> threadShortResults;
        const size_t qMaxSeqLen = qdbr->getMaxSeqLen();
        Sequence qSeq(qMaxSeqLen, querySeqType, subMat, 0, false, par.compBiasCorrection);
        Sequence tSeq(tdbr->getMaxSeqLen(), targetSeqType, subMat, 0, false, par.compBiasCorrection);
        Sequence *seqAux = (qAuxProfileDbr != NULL)
            ? new Sequence(qAuxProfileDbr->getMaxSeqLen(), Parameters::DBTYPE_HMM_PROFILE, subMatAux, 0, false, false, false)
            : NULL;
        std::vector<int8_t> auxTable;
        bool haveAuxTable = false;
        SmithWaterman aligner(qMaxSeqLen, subMat->alphabetSize,
                              par.compBiasCorrection, par.compBiasCorrectionScale, NULL);
        // The gapless scan has its own runtime-dispatched implementation; the striped
        // Smith-Waterman aligner above is only needed for alignmentMode != 0.
        UngappedAligner *ungappedAligner = NULL;
        if (alignmentMode == 0) {
            ungappedAligner = new UngappedAligner(qMaxSeqLen, subMat->alphabetSize,
                                                  par.compBiasCorrection, par.compBiasCorrectionScale);
        }

        // A packed DB doesn't have left-over space for masking
        Masker masker(*subMat);
        const bool maskPacked = (par.maskNrepeats > 0) && targetHasAux;

        std::string resultBuffer;
        resultBuffer.reserve(262144);
        for (size_t id = 0; id < qdbr->getSize(); id++) {
            char *querySeqData = qdbr->getData(id, thread_idx);
            DBKeyType queryKey = qdbr->getDbKey(id);
            unsigned int querySeqLen = qdbr->getSeqLen(id);

            qSeq.mapSequence(id, queryKey, querySeqData, querySeqLen);
            // as on the GPU, only the targets are masked
            if (useAux) {
                haveAuxTable = fillAuxTable(auxTable, auxStates, qSeq, queryKey, subMatAux, qAuxProfileDbr, seqAux, thread_idx);
                if (haveAuxTable == false && thread_idx == 0) {
                    Debug(Debug::WARNING) << "No matching aux-channel profile for query " << queryKey
                                          << "; scoring its aux channel as 0\n";
                }
            }
//            qSeq.printProfileStatePSSM();
            const int8_t *queryMat = Parameters::isEqualDbtype(qSeq.getSeqType(), Parameters::DBTYPE_HMM_PROFILE)
                                     ? qSeq.getAlignmentProfile() : tinySubMat;
            if (alignmentMode == 0) {
                ungappedAligner->initQuery(&qSeq, queryMat, subMat);
            } else {
                aligner.ssw_init(&qSeq, queryMat, subMat);
            }
#pragma omp for schedule(dynamic, 1024) nowait
            for (size_t tId = 0; tId < tdbr->getSize(); tId++) {
                DBKeyType targetKey = tdbr->getDbKey(tId);
                if(taxonomyHook != NULL){
                    TaxID currTax = taxonomyHook->taxonomyMapping->lookup(targetKey);
                    if (taxonomyHook->expression[thread_idx]->isAncestor(currTax) == false) {
                        continue;
                    }
                }

                const bool isIdentity = (queryKey == targetKey && (par.includeIdentity || sameDB))? true : false;
                if(sequenceLookup == NULL){
                    char * targetSeq = tdbr->getData(tId, thread_idx);
                    unsigned int targetSeqLen = tdbr->getSeqLen(tId);
                    tSeq.mapSequence(tId, targetKey, targetSeq, targetSeqLen);
                    // Soft-mask remap: mmseqs stores soft-masked residues offset by +32 and
                    // lowercase-masked ones as ASCII 'a'..'z', so both ranges are folded to X here.
                    // A packed DB has no such convention -- its bytes use the whole
                    // range (primary * auxAlphabetSize + aux), so 32..52 and >= 97 are ordinary
                    // states. Applying this to a packed DB masks ~84% of all target residues to X
                    // and destroys the alignment. Same failure mode as maskLowerCaseLetter on the
                    // GPU path; skip it whenever the target carries the aux channel.
                    if (targetHasAux == false) {
                        unsigned char xChar = subMat->aa2num[static_cast<int>('X')];
                        for (int i = 0; i < tSeq.L; i++) {
                            tSeq.numSequence[i] = ((targetSeq[i] >= 32 && targetSeq[i] <= 52) || targetSeq[i] >= 97)  ? xChar : tSeq.numSequence[i];
                        }
                    }
                    if (maskPacked) {
                        masker.maskSequence(tSeq, false, par.maskProb, false, par.maskNrepeats);
                    }
                }else{
                    tSeq.mapSequence(tId, targetKey, sequenceLookup->getSequence(tId));
                }
                float queryLength = qSeq.L;
                float targetLength = tSeq.L;
                if(Util::canBeCovered(par.covThr, par.covMode, queryLength, targetLength)==false){
                    continue;
                }

                bool hasEvalue = true;
                int score;
                int bestPrimaryDiagonal = 0;
                if (alignmentMode == 0) {
                    if (useAux) {
                        // ask for the diagonal too: the aux rescore needs the alignment this pass
                        // found, and recovering it afterwards would mean rescanning the matrix
                        score = ungappedAligner->score(tSeq.numSequence, tSeq.L, bestPrimaryDiagonal);
                    } else {
                        score = ungappedAligner->score(tSeq.numSequence, tSeq.L);
                    }
                    // the byte score saturates; on packed DBs, score such pairs exactly, as the GPU does
                    if (targetHasAux && score >= ungappedAligner->saturationScore()) {
                        score = ungappedAligner->scoreExact(tSeq.numSequence, tSeq.L, bestPrimaryDiagonal);
                    }
                } else {
                    std::string backtrace;
                    s_align res;
                    if (isIdentity) {
                        res = aligner.scoreIdentical(
                                tSeq.numSequence, tSeq.L, evaluer, Matcher::SCORE_ONLY, backtrace
                        );
                    } else {
                        res = aligner.ssw_align(
                                tSeq.numSequence,
                                tSeq.L,
                                backtrace,
                                par.gapOpen.values.aminoacid(),
                                par.gapExtend.values.aminoacid(),
                                Matcher::SCORE_ONLY,
                                par.evalThr,
                                evaluer,
                                par.covMode,
                                par.covThr,
                                par.correlationScoreWeight,
                                qSeq.L / 2
                        );
                    }
                    score = res.score1;
                    // check if evalThr != inf
                    double evalue = 0.0;
                    if (par.evalThr < std::numeric_limits<double>::max()) {
                        evalue = evaluer->computeEvalue(score, qSeq.L);
                    }
                    hasEvalue = (evalue <= par.evalThr);
                }
                // With the aux channel on, --min-ungapped-score has to be applied to the *combined*
                // score. Applying it here to the primary-only score would
                // discard pairs the aux term would have lifted over the threshold. Phase 1
                // therefore only uses a >0 floor and the real threshold is applied after the
                // rescore; the floor keeps the candidate set bounded to targets with some primary signal.
                bool hasDiagScore = useAux ? (score > 0) : (score > par.minDiagScoreThr);
                if (isIdentity || (hasDiagScore && hasEvalue)) {
                    hit_t hit;
                    hit.seqId = targetKey;
                    hit.prefScore = score;
                    // keep the diagonal for the aux rescore
                    hit.diagonal = useAux ? bestPrimaryDiagonal : 0;
                    threadShortResults.emplace_back(hit);
                }
            }
            if (useAux == false && threadShortResults.size() > par.maxResListLen) {
                std::nth_element(threadShortResults.begin(), threadShortResults.begin() + par.maxResListLen,
                                 threadShortResults.end(), hit_t::compareHitsByScoreAndId);
                threadShortResults.resize(par.maxResListLen);
            }
#pragma omp critical
            {
                shortResults.insert(shortResults.end(), threadShortResults.begin(), threadShortResults.end());
                threadShortResults.clear();
            }
#pragma omp barrier
            if (useAux) {
                // rank by the primary score and decide how many hits get the aux channel
#pragma omp master
                {
                    SORT_PARALLEL(shortResults.begin(), shortResults.end(), hit_t::compareHitsByScoreAndId);
                    rescoreCount = std::min(topNAux, shortResults.size());
                    shortResults.resize(rescoreCount);
                }
#pragma omp barrier
                // add the aux channel to the top-K on the best primary diagonal
#pragma omp for schedule(dynamic, 16)
                for (size_t i = 0; i < rescoreCount; i++) {
                    const size_t tId = tdbr->getId(shortResults[i].seqId);
                    if (tId == UINT_MAX) {
                        continue;
                    }
                    if (sequenceLookup == NULL) {
                        tSeq.mapSequence(tId, shortResults[i].seqId,
                                         tdbr->getData(tId, thread_idx), tdbr->getSeqLen(tId));
                    } else {
                        tSeq.mapSequence(tId, shortResults[i].seqId, sequenceLookup->getSequence(tId));
                    }
                    if (tSeq.numSequenceAux == NULL || haveAuxTable == false) {
                        continue;
                    }
                    const int diagonal = shortResults[i].diagonal;
                    shortResults[i].prefScore += scoreAuxOnDiagonal(auxTable, auxStates, qSeq.L, tSeq.numSequenceAux, tSeq.L, diagonal);
                }
#pragma omp barrier
                // now apply --min-ungapped-score to the combined score (identity hits are always
                // kept, matching phase 1 and the GPU path)
#pragma omp master
                {
                    const bool keepIdentity = (par.includeIdentity || sameDB);
                    size_t kept = 0;
                    for (size_t i = 0; i < shortResults.size(); i++) {
                        const bool isIdentity = (queryKey == shortResults[i].seqId) && keepIdentity;
                        if (isIdentity || shortResults[i].prefScore > par.minDiagScoreThr) {
                            shortResults[kept++] = shortResults[i];
                        }
                    }
                    shortResults.resize(kept);
                }
#pragma omp barrier
            }
#pragma omp master
            {
                SORT_PARALLEL(shortResults.begin(), shortResults.end(), hit_t::compareHitsByScoreAndId);
                size_t maxSeqs = std::min(par.maxResListLen, shortResults.size());
                for (size_t i = 0; i < maxSeqs; ++i) {
                    size_t len = QueryMatcher::prefilterHitToBuffer(buffer, shortResults[i]);
                    resultBuffer.append(buffer, len);
                }

                resultWriter.writeData(resultBuffer.c_str(), resultBuffer.length(), queryKey, 0);
                resultBuffer.clear();
                shortResults.clear();
                progress.updateProgress();
            }
#pragma omp barrier
        }
        delete seqAux;
        delete ungappedAligner;
    }
}

int prefilterInternal(int argc, const char **argv, const Command &command, int mode) {
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);
    int outputDbtype = (par.prefMode == Parameters::PREF_MODE_UNGAPPED_AND_GAPPED)
                      ? Parameters::DBTYPE_ALIGNMENT_RES : Parameters::DBTYPE_PREFILTER_RES;
    DBWriter resultWriter(par.db3.c_str(), par.db3Index.c_str(), 1, par.compressed, outputDbtype);
    resultWriter.open();
    bool sameDB = (par.db2.compare(par.db1) == 0);
    bool touch = (par.preloadMode != Parameters::PRELOAD_MODE_MMAP);
    IndexReader tDbrIdx(par.db2, par.threads, IndexReader::SEQUENCES, (touch) ? (IndexReader::PRELOAD_INDEX | IndexReader::PRELOAD_DATA) : 0 );
    IndexReader * qDbrIdx = NULL;
    DBReader<DBKeyType> * qdbr = NULL;
    DBReader<DBKeyType> * tdbr = tDbrIdx.sequenceReader;

    if (par.gpu == true) {
        const bool isGpuDb = DBReader<DBKeyType>::getExtendedDbtype(tdbr->getDbtype()) & Parameters::DBTYPE_EXTENDED_GPU;
        if (isGpuDb == false) {
            Debug(Debug::ERROR) << "Database " << FileUtil::baseName(par.db2) << " is not a valid GPU database\n" 
                                << "Please call: makepaddedseqdb " << FileUtil::baseName(par.db2) << " " << FileUtil::baseName(par.db2) << "_pad\n";
            EXIT(EXIT_FAILURE);
        }
    }

    const int targetSeqType = tdbr->getDbtype();
    int querySeqType;
    if (sameDB == true) {
        qDbrIdx = &tDbrIdx;
        qdbr = tdbr;
        querySeqType = targetSeqType;
    } else {
        // open the sequence, prefiltering and output databases
        qDbrIdx = new IndexReader(par.db1, par.threads, IndexReader::SEQUENCES, (touch) ? IndexReader::PRELOAD_INDEX : 0);
        qdbr = qDbrIdx->sequenceReader;
        querySeqType = qdbr->getDbtype();
    }

    SequenceLookup * sequenceLookup = NULL;
    if(Parameters::isEqualDbtype(tDbrIdx.getDbtype(), Parameters::DBTYPE_INDEX_DB)){
        PrefilteringIndexData data = PrefilteringIndexReader::getMetadata(tDbrIdx.index);
        if(data.splits == 1){
            sequenceLookup = PrefilteringIndexReader::getSequenceLookup(0, tDbrIdx.index, par.preloadMode);
        }
    }
    BaseMatrix *subMat;
    EvalueComputation * evaluer;
    int8_t * tinySubMat;
    if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)) {
        subMat = new NucleotideMatrix(par.scoringMatrixFile.values.nucleotide().c_str(), 1.0, 0.0);
        evaluer = new EvalueComputation(tdbr->getAminoAcidDBSize(), subMat, par.gapOpen.values.nucleotide(), par.gapExtend.values.nucleotide());
        tinySubMat = new int8_t[subMat->alphabetSize*subMat->alphabetSize];
        for (int i = 0; i < subMat->alphabetSize; i++) {
            for (int j = 0; j < subMat->alphabetSize; j++) {
                tinySubMat[i*subMat->alphabetSize + j] = subMat->subMatrix[i][j];
            }
        }
    } else {
        // keep score bias at 0.0 (improved ROC)
        subMat = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, 0.0);
        evaluer = new EvalueComputation(tdbr->getAminoAcidDBSize(), subMat, par.gapOpen.values.aminoacid(), par.gapExtend.values.aminoacid());
        tinySubMat = new int8_t[subMat->alphabetSize*subMat->alphabetSize];
        for (int i = 0; i < subMat->alphabetSize; i++) {
            for (int j = 0; j < subMat->alphabetSize; j++) {
                tinySubMat[i*subMat->alphabetSize + j] = subMat->subMatrix[i][j];
            }
        }
    }


    // Build the auxiliary substitution matrix so the prefilter can add the aux channel.
    // Two conditions: the target DB carries the packed flag, and aux scoring is on.
    // Either failing leaves subMatAux NULL and the primary alphabet is scored alone.
    const Sequence::SeqAuxInfo *auxInfoTarget = Sequence::getAuxInfo(targetSeqType);
    const bool packedTargetDb =
        (DBReader<DBKeyType>::getExtendedDbtype(tdbr->getDbtype()) & Parameters::DBTYPE_EXTENDED_AUX_SEQ) != 0;
    const bool packedTarget = packedTargetDb && par.useAuxScoring;
    if (packedTargetDb && par.useAuxScoring == false) {
        Debug(Debug::INFO) << "aux channel disabled; scoring the primary alphabet only\n";
    }
    BaseMatrix *subMatAux = NULL;
    DBReader<DBKeyType> *qAuxProfileDbr = NULL;
    if (packedTarget) {
        if (auxInfoTarget == NULL || auxInfoTarget->auxMatData == NULL) {
            Debug(Debug::ERROR) << "Cannot find the auxiliary substitution matrix for the prefilter\n";
            EXIT(EXIT_FAILURE);
        }
        subMatAux = Sequence::getAuxSubMat(*auxInfoTarget, 2.0, -0.2f);
        qAuxProfileDbr = Prefiltering::openAuxProfileDb(par.db1, qdbr->getDbtype(), par.threads);
    }

    QueryMatcherTaxonomyHook * taxonomyHook = NULL;
    if(par.PARAM_TAXON_LIST.wasSet){
        taxonomyHook = new QueryMatcherTaxonomyHook(par.db2, tdbr, par.taxonList, par.threads);
    }
    if(par.gpu){
#ifdef HAVE_CUDA
        runFilterOnGpu(par, subMat, subMatAux, qdbr, tdbr, qAuxProfileDbr, sameDB,
                       resultWriter, evaluer, taxonomyHook);
#else
        Debug(Debug::ERROR) << "MMseqs2 was compiled without CUDA support\n";
        EXIT(EXIT_FAILURE);
#endif
    }else{
        runFilterOnCpu(par, subMat, subMatAux, tinySubMat, qdbr, tdbr, qAuxProfileDbr, sequenceLookup, sameDB,
                   resultWriter, evaluer, taxonomyHook,  mode);
    }
    if (qAuxProfileDbr != NULL) {
        qAuxProfileDbr->close();
        delete qAuxProfileDbr;
    }

    resultWriter.close();

    if(taxonomyHook != NULL){
        delete taxonomyHook;
    }

    if (sequenceLookup != NULL) {
        delete sequenceLookup;
    }

    if(sameDB == false){
        delete qDbrIdx;
    }

    delete [] tinySubMat;
    delete subMat;
    if (subMatAux != NULL) {
        delete subMatAux;
    }
    delete evaluer;

    return 0;
}

int ungappedprefilter(int argc, const char **argv, const Command &command) {
    return prefilterInternal(argc, argv, command, 0);
}

int gappedprefilter(int argc, const char **argv, const Command &command) {
    return prefilterInternal(argc, argv, command, 1);
}
