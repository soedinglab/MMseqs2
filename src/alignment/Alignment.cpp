#include "Alignment.h"
#include "SwipeAligner.h"
#include "Util.h"
#include "Debug.h"
#include "Matcher.h"
#include "QueryMatcher.h"
#include "DBWriter.h"
#include "IndexReader.h"
#include "NucleotideMatrix.h"
#include "SubstitutionMatrix.h"
#include "SubstitutionMatrixProfileStates.h"
#include "FileUtil.h"
#include "Parameters.h"
#include "FastSort.h"
#include "Sequence.h"

#ifdef OPENMP
#include <omp.h>
#endif

static int computeExactMinScore(EvalueComputation &evaluer, double evalThr, size_t qLen);

Alignment::Alignment(const std::string &querySeqDB, const std::string &targetSeqDB,
                     const std::string &prefDB, const std::string &prefDBIndex,
                     const std::string &outDB, const std::string &outDBIndex, const Parameters &par, const bool lcaAlign) :
        covThr(par.covThr), canCovThr(par.covThr), covMode(par.covMode), seqIdMode(par.seqIdMode), evalThr(par.evalThr), seqIdThr(par.seqIdThr),
        alnLenThr(par.alnLenThr), includeIdentity(par.includeIdentity), addBacktrace(par.addBacktrace), realign(par.realign), scoreBias(par.scoreBias), realignScoreBias(par.realignScoreBias), realignMaxSeqs(par.realignMaxSeqs),
        threads(static_cast<unsigned int>(par.threads)), compressed(par.compressed), outDB(outDB), outDBIndex(outDBIndex),
        maxSeqLen(par.maxSeqLen), compBiasCorrection(par.compBiasCorrection), compBiasCorrectionScale(par.compBiasCorrectionScale), altAlignment(par.altAlignment), alignmentOutputMode(par.alignmentOutputMode),
        maxAccept(static_cast<unsigned int>(par.maxAccept)), maxReject(static_cast<unsigned int>(par.maxRejected)), wrappedScoring(par.wrappedScoring),
        lcaAlign(lcaAlign), qdbr(NULL), qDbrIdx(NULL), tdbr(NULL), tDbrIdx(NULL) {
    unsigned int alignmentMode = par.alignmentMode;
    if (alignmentMode == Parameters::ALIGNMENT_MODE_UNGAPPED) {
        Debug(Debug::ERROR) << "Use rescorediagonal for ungapped alignment mode.\n";
        EXIT(EXIT_FAILURE);
    }

    if (lcaAlign == false && addBacktrace == true) {
        alignmentMode = Parameters::ALIGNMENT_MODE_SCORE_COV_SEQID;
    }

    if (lcaAlign == true) {
        lcaSwMode = initSWMode(std::max(alignmentMode, (unsigned int)Parameters::ALIGNMENT_MODE_SCORE_ONLY), 0.0f, 0.0f);
        realign = true;
        realignScoreBias = 0.0f;
        realignMaxSeqs = 1;
        addBacktrace = false;
    }

    if (realign == true) {
        realignSwMode = initSWMode(std::max(alignmentMode, (unsigned int)Parameters::ALIGNMENT_MODE_SCORE_COV), 0.0f, 0.0f);
        alignmentMode = Parameters::ALIGNMENT_MODE_SCORE_ONLY;
        realignCov = par.covThr;
        covThr = 0.0;
        if (addBacktrace == false && lcaAlign == false) {
            Debug(Debug::WARNING) << "Turn on backtrace for realign.\n";
            addBacktrace = true;
        }
    }

    uint16_t extended = DBReader<DBKeyType>::getExtendedDbtype(FileUtil::parseDbType(prefDB.c_str()));
    bool touch = (par.preloadMode != Parameters::PRELOAD_MODE_MMAP);
    tDbrIdx = new IndexReader(targetSeqDB, par.threads,
                              extended & Parameters::DBTYPE_EXTENDED_INDEX_NEED_SRC ? IndexReader::SRC_SEQUENCES : IndexReader::SEQUENCES,
                              (touch) ? (IndexReader::PRELOAD_INDEX | IndexReader::PRELOAD_DATA) : 0);
    tdbr = tDbrIdx->sequenceReader;
    targetSeqType = tdbr->getDbtype();
    sameQTDB = (targetSeqDB.compare(querySeqDB) == 0);
    if (sameQTDB == true) {
        qDbrIdx = tDbrIdx;
        qdbr = tdbr;
        querySeqType = targetSeqType;
    } else {
        // open the sequence, prefiltering and output databases
        qDbrIdx = new IndexReader(par.db1, par.threads,
                                  extended & Parameters::DBTYPE_EXTENDED_INDEX_NEED_SRC ? IndexReader::SRC_SEQUENCES : IndexReader::SEQUENCES,
                                  (touch) ? IndexReader::PRELOAD_INDEX : 0);
        qdbr = qDbrIdx->sequenceReader;
        querySeqType = qdbr->getDbtype();
    }

    if (altAlignment > 0) {
        if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)) {
            Debug(Debug::ERROR) << "Alternative alignments are not supported for nucleotides.\n";
            EXIT(EXIT_FAILURE);
        }
//        if(realign==true){
//            Debug(Debug::ERROR) << "Alternative alignments do not supported realignment.\n";
//            EXIT(EXIT_FAILURE);
//        }
        alignmentMode = std::max(alignmentMode, (unsigned int)Parameters::ALIGNMENT_MODE_SCORE_COV);
    }
    swMode = initSWMode(lcaAlign ? lcaSwMode : alignmentMode, par.covThr, par.seqIdThr);
    // print out mode and check for errors
    switch (swMode) {
        case Matcher::SCORE_ONLY:
            Debug(Debug::INFO) << "Compute score only\n";
            break;
        case Matcher::SCORE_COV:
            Debug(Debug::INFO) << "Compute score and coverage\n";
            break;
        case Matcher::SCORE_COV_SEQID:
            Debug(Debug::INFO) << "Compute score, coverage and sequence identity\n";
            break;
        default:
            Debug(Debug::ERROR) << "Wrong swMode mode\n";
            EXIT(EXIT_FAILURE);
    }

    if (wrappedScoring) {
        maxSeqLen = maxSeqLen * 2;
        if (!Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)) {
            Debug(Debug::ERROR) << "Wrapped scoring is only supported for nucleotides\n";
            EXIT(EXIT_FAILURE);
        }

        if (realign == true) {
            Debug(Debug::ERROR) << "Alternative alignments do not support wrapped scoring\n";
            EXIT(EXIT_FAILURE);
        }
    }

    //qdbr->readMmapedDataInMemory();
    // make sure to touch target after query, so if there is not enough memory for the query, at least the targets
    // might have had enough space left to be residung in the page cache
    if (sameQTDB == false && tDbrIdx == NULL && par.preloadMode != Parameters::PRELOAD_MODE_MMAP) {
        tdbr->readMmapedDataInMemory();
    }

    if (qdbr->getSize() <= threads) {
        threads = qdbr->getSize();
    }

    if (querySeqType == -1 || targetSeqType == -1) {
        Debug(Debug::ERROR) << "Please recreate your database or add a .dbtype file to your sequence/profile database.\n";
        EXIT(EXIT_FAILURE);
    }

    Debug(Debug::INFO) << "Query database size: "  << qdbr->getSize() << " type: " << Parameters::getDbTypeName(querySeqType) << "\n";
    Debug(Debug::INFO) << "Target database size: " << tdbr->getSize() << " type: " << Parameters::getDbTypeName(targetSeqType) << "\n";

    prefdbr = new DBReader<DBKeyType>(prefDB.c_str(), prefDBIndex.c_str(), threads, DBReader<DBKeyType>::USE_DATA|DBReader<DBKeyType>::USE_INDEX);
    prefdbr->open(DBReader<DBKeyType>::LINEAR_ACCCESS);
    reversePrefilterResult = Parameters::isEqualDbtype(prefdbr->getDbtype(), Parameters::DBTYPE_PREFILTER_REV_RES);

    correlationScoreWeight = par.correlationScoreWeight;
    if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)) {
        m = new NucleotideMatrix(par.scoringMatrixFile.values.nucleotide().c_str(), 1.0, scoreBias);
        gapOpen = par.gapOpen.values.nucleotide();
        gapExtend = par.gapExtend.values.nucleotide();
        zdrop = par.zdrop;
    } else {
        // keep score bias at 0.0 (improved ROC)
        // this is where profile-profile alignment drops to
        m = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, scoreBias);
        gapOpen = par.gapOpen.values.aminoacid();
        gapExtend = par.gapExtend.values.aminoacid();
    }

    realign_m = NULL;
    if (realign == true && realignScoreBias != 0.0f) {
        if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)) {
            realign_m = new NucleotideMatrix(par.scoringMatrixFile.values.nucleotide().c_str(), 1.0, scoreBias + realignScoreBias);
        } else {
            realign_m = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, scoreBias + realignScoreBias);
        }
    }
}

unsigned int Alignment::initSWMode(unsigned int alignmentMode, float covThr, float seqIdThr) {
    unsigned int swMode = Matcher::SCORE_ONLY;
    switch (alignmentMode) {
        case Parameters::ALIGNMENT_MODE_FAST_AUTO:
            if(covThr > 0.0 && seqIdThr == 0.0) {
                swMode = Matcher::SCORE_COV; // fast
            } else if(covThr > 0.0 && seqIdThr > 0.0) { // if seq id is needed
                swMode = Matcher::SCORE_COV_SEQID; // slowest
            } else {
                swMode = Matcher::SCORE_ONLY;
            }
            break;
        case Parameters::ALIGNMENT_MODE_SCORE_COV:
            swMode = Matcher::SCORE_COV; // fast
            break;
        case Parameters::ALIGNMENT_MODE_SCORE_COV_SEQID:
            swMode = Matcher::SCORE_COV_SEQID; // slowest
            break;
        default:
            swMode = Matcher::SCORE_ONLY;
            break;
    }

    return swMode;
}

Alignment::~Alignment() {
    if (realign_m != NULL) {
        delete realign_m;
    }
    delete m;

    if (tDbrIdx != NULL) {
        delete tDbrIdx;
    }else{
        tdbr->close();
        delete tdbr;
    }

    if (sameQTDB == false) {
        if(qDbrIdx != NULL){
            delete qDbrIdx;
        }else{
            qdbr->close();
            delete qdbr;
        }
    }

    prefdbr->close();
    delete prefdbr;
}

void Alignment::run(const unsigned int mpiRank, const unsigned int mpiNumProc) {

    size_t dbFrom = 0;
    size_t dbSize = 0;
    prefdbr->decomposeDomainByAminoAcid(mpiRank, mpiNumProc, &dbFrom, &dbSize);

    Debug(Debug::INFO) << "Compute split from " << dbFrom << " to " << (dbFrom + dbSize) << "\n";
    std::pair<std::string, std::string> tmpOutput = Util::createTmpFileNames(outDB, outDBIndex, mpiRank);
    run(tmpOutput.first, tmpOutput.second, dbFrom, dbSize, true);

#ifdef HAVE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    if (MMseqsMPI::isMaster()) {
        std::vector<std::pair<std::string, std::string> > splitFiles;
        for (unsigned int proc = 0; proc < mpiNumProc; proc++) {
            splitFiles.push_back(Util::createTmpFileNames(outDB, outDBIndex, proc));
        }

        // merge output databases
        DBWriter::mergeResults(outDB, outDBIndex, splitFiles);
    }
}

void Alignment::run() {
    run(outDB, outDBIndex, 0, prefdbr->getSize(), false);
}

void Alignment::run(const std::string &outDB, const std::string &outDBIndex, const size_t dbFrom, const size_t dbSize, bool merge) {
    int dbtype = Parameters::DBTYPE_ALIGNMENT_RES;
    if (alignmentOutputMode == Parameters::ALIGNMENT_OUTPUT_CLUSTER) {
        dbtype = Parameters::DBTYPE_CLUSTER_RES;
    }
    dbtype = DBReader<DBKeyType>::setExtendedDbtype(dbtype, DBReader<DBKeyType>::getExtendedDbtype(prefdbr->getDbtype()));
    DBWriter dbw(outDB.c_str(), outDBIndex.c_str(), threads, compressed, dbtype);
    dbw.open();

    // handle no alignment case early, below would divide by 0 otherwise
    if (dbSize == 0) {
        dbw.close(merge);
        return;
    }

    EvalueComputation evaluer(tdbr->getAminoAcidDBSize(), this->m, gapOpen, gapExtend);
    const bool isQueryAA = Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_AMINO_ACIDS);
    const bool isQueryProfile = Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_HMM_PROFILE);
    const size_t minSwipeBatch = SwipeAligner::minBatchSize();
    const bool isSwipeEnabled = (SwipeAligner::isSupported()
                                 && wrappedScoring == false && correlationScoreWeight == 0.0f
                                 && gapOpen >= gapExtend
                                 && gapOpen <= INT8_MAX && gapExtend <= INT8_MAX
                                 && m->alphabetSize <= SwipeAligner::MAX_LETTERS
                                 && maxAccept >= minSwipeBatch && maxReject >= minSwipeBatch
                                 && (isQueryAA || isQueryProfile)
                                 && Parameters::isEqualDbtype(targetSeqType, Parameters::DBTYPE_AMINO_ACIDS));

    size_t totalMemory = Util::getTotalSystemMemory();
    size_t flushSize = 1000000;
    if (totalMemory > prefdbr->getTotalDataSize()) {
        flushSize = dbSize;
    }
    size_t iterations = static_cast<size_t>(ceil(static_cast<double>(dbSize) / static_cast<double>(flushSize)));

    size_t alignmentsNum = 0;
    size_t totalPassedNum = 0;
    for (size_t i = 0; i < iterations; i++) {
        size_t start = dbFrom + (i * flushSize);
        size_t bucketSize = std::min(dbSize - (i * flushSize), flushSize);
        Debug::Progress progress(bucketSize);

#pragma omp parallel num_threads(threads)
        {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
            std::string alnResultsOutString;
            alnResultsOutString.reserve(1024*1024);
            char buffer[1024 + 32768*4];
            const size_t qMaxSeqLen = wrappedScoring ? (size_t)qdbr->getMaxSeqLen() * 2 : (size_t)qdbr->getMaxSeqLen();
            const size_t tMaxSeqLen = (size_t)tdbr->getMaxSeqLen();
            Sequence qSeq(qMaxSeqLen, querySeqType, m, 0, false, compBiasCorrection);
            Sequence dbSeq(tMaxSeqLen, targetSeqType, m, 0, false, compBiasCorrection);
            const size_t maxMatcherSeqLen = Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)
                                            ? maxSeqLen : qMaxSeqLen;

            std::vector<Matcher::result_t> swResults;
            swResults.reserve(300);
            Matcher matcher(querySeqType, maxMatcherSeqLen, tMaxSeqLen, m, &evaluer, compBiasCorrection, compBiasCorrectionScale, gapOpen, gapExtend, correlationScoreWeight, zdrop);

            std::vector<Matcher::result_t> swRealignResults;
            Matcher *realigner = NULL;
            if (realign == true) {
                swRealignResults.reserve(300);
                realigner = &matcher;
                if (realign_m != NULL) {
                    realigner = new Matcher(querySeqType, maxMatcherSeqLen, tMaxSeqLen, realign_m, &evaluer, compBiasCorrection, compBiasCorrectionScale, gapOpen, gapExtend, 0.0, zdrop);
                }
            }

            std::string queryToWrap;
            queryToWrap.reserve(maxSeqLen * 2);

            SwipeAligner *swipeAligner = isSwipeEnabled ? new SwipeAligner(m, compBiasCorrection, compBiasCorrectionScale, gapOpen, gapExtend) : NULL;
            struct ChunkHit {
                DBKeyType dbKey;
                size_t dbId;
                int diagonal;
                bool isReverse;
                bool isIdentity;
                bool canCov;
                size_t swipeIdx;
            };
            std::vector<ChunkHit> chunkHits;
            std::vector<unsigned char> swipeSequences;
            std::vector<const unsigned char *> swipeTargets;
            std::vector<int> swipeLengths;
            std::vector<s_align> swipeAlignments;
            AltAliBuffers altBuf;

            const char* words[10];

#pragma omp for schedule(dynamic, 5) reduction(+: alignmentsNum, totalPassedNum)
            for (size_t id = start; id < (start + bucketSize); id++) {
                progress.updateProgress();

                // get the prefiltering list
                char *data, *origData;
                data = origData = prefdbr->getData(id, thread_idx);
                DBKeyType queryDbKey = prefdbr->getDbKey(id);
                size_t origQueryLen = 0;
                // only load query data if data != \0
                if (*data != '\0') {
                    size_t qId = qdbr->getId(queryDbKey);
                    char *querySeqData = qdbr->getData(qId, thread_idx);
                    if (querySeqData == NULL) {
                        Debug(Debug::ERROR) << "Query sequence " << queryDbKey
                                            << " is required in the prefiltering, but is not contained in the query sequence database.\nPlease check your database.\n";
                        EXIT(EXIT_FAILURE);
                    }
                    size_t queryLen = qdbr->getSeqLen(qId);
                    origQueryLen = queryLen;
                    if (wrappedScoring) {
                        queryToWrap = std::string(querySeqData, queryLen);
                        queryToWrap = queryToWrap + queryToWrap;
                        querySeqData = (char*)(queryToWrap).c_str();
                        queryLen = origQueryLen*2;
                    }

                    qSeq.mapSequence(qId, queryDbKey, querySeqData, queryLen);
                    if (swipeAligner == NULL) {
                        matcher.initQuery(&qSeq);
                    }
                }

                // parse the prefiltering list and calculate a Smith-Waterman alignment for each sequence in the list
                size_t passedNum = 0;
                unsigned int rejected = 0;
                bool swipeQueryInit = false;
                bool matcherQueryInit = (swipeAligner == NULL);
                int exactSMin = (swipeAligner != NULL && *data != '\0')
                                    ? computeExactMinScore(evaluer, evalThr, origQueryLen) : 0;
                while (*data != '\0' && passedNum < maxAccept && rejected < maxReject) {
                    const size_t remBudget = std::min<size_t>(maxAccept - passedNum, maxReject - rejected);
                    const size_t maxBatch = (swipeAligner != NULL && remBudget >= minSwipeBatch) ? std::min<size_t>(512, remBudget) : 1;
                    chunkHits.clear();
                    swipeSequences.clear();
                    swipeLengths.clear();
                    for (; *data != '\0' && chunkHits.size() < maxBatch; ) {
                        Util::parseKey(data, buffer);
                        const DBKeyType dbKey = Util::fast_atoi<DBKeyType>(buffer);
                        size_t elements = Util::getWordsOfLine(data, words, 10);
                        int diagonal = 0;
                        bool isReverse = false;
                        if (elements == 3) {
                            hit_t hit = QueryMatcher::parsePrefilterHit(data);
                            isReverse = reversePrefilterResult && (hit.prefScore < 0);
                            diagonal = hit.diagonal;
                        }
                        data = Util::skipLine(data);

                        const size_t dbId = tdbr->getId(dbKey);
                        if (dbId == DB_ENTRY_NOT_FOUND) {
                            Debug(Debug::ERROR) << "Sequence " << dbKey << " is required in the prefiltering, but is not contained in the target sequence database!\nPlease check your database.\n";
                            EXIT(EXIT_FAILURE);
                        }
                        const bool isIdentity = (queryDbKey == dbKey && (includeIdentity || sameQTDB));
                        const bool canCov = Util::canBeCovered(canCovThr, covMode, static_cast<float>(origQueryLen), static_cast<float>(tdbr->getSeqLen(dbId)));
                        chunkHits.push_back({dbKey, dbId, diagonal, isReverse, isIdentity, canCov, SIZE_MAX});
                    }

                    if (swipeAligner != NULL) {
                        size_t swipeCount = 0;
                        for (size_t h = 0; h < chunkHits.size(); h++) {
                            if (chunkHits[h].canCov && chunkHits[h].isIdentity == false) {
                                swipeCount++;
                            }
                        }
                        if (swipeCount >= minSwipeBatch) {
                            swipeAlignments.resize(swipeCount);
                            swipeTargets.resize(swipeCount);
                            size_t idx = 0;
                            for (size_t h = 0; h < chunkHits.size(); h++) {
                                if (chunkHits[h].canCov && chunkHits[h].isIdentity == false) {
                                    const size_t dbId = chunkHits[h].dbId;
                                    char *tSeqData = tdbr->getData(dbId, thread_idx);
                                    if (tSeqData == NULL) {
                                        Debug(Debug::ERROR) << "Sequence " << chunkHits[h].dbKey << " is required in the prefiltering, but is not contained in the target sequence database!\nPlease check your database.\n";
                                        EXIT(EXIT_FAILURE);
                                    }
                                    dbSeq.mapSequence(dbId, chunkHits[h].dbKey, tSeqData, tdbr->getSeqLen(dbId));
                                    chunkHits[h].swipeIdx = idx++;
                                    swipeSequences.insert(swipeSequences.end(), dbSeq.numSequence, dbSeq.numSequence + dbSeq.L);
                                    swipeLengths.push_back(dbSeq.L);
                                }
                            }
                            if (swipeQueryInit == false) {
                                swipeAligner->initQuery(&qSeq);
                                swipeQueryInit = true;
                            }
                            size_t off = 0;
                            for (size_t k = 0; k < swipeCount; k++) {
                                swipeTargets[k] = swipeSequences.data() + off;
                                off += static_cast<size_t>(swipeLengths[k]);
                            }
                            swipeAligner->alignForward(swipeCount, swipeTargets.data(), swipeLengths.data(), swipeAlignments.data(), exactSMin);
                        }
                    }

                    for (size_t h = 0; h < chunkHits.size(); h++) {
                        const ChunkHit &ch = chunkHits[h];
                        // check if the sequences could pass the coverage threshold
                        if (ch.canCov == false) {
                            rejected++;
                            continue;
                        }

                        const s_align *forward = (ch.swipeIdx != SIZE_MAX && swipeAlignments[ch.swipeIdx].word < 2)
                                                 ? &swipeAlignments[ch.swipeIdx] : NULL;
                        // Fast-reject non-identity SWIPE hits below exact E-value score threshold
                        if (forward != NULL && ch.isIdentity == false && static_cast<int>(forward->score1) < exactSMin) {
                            alignmentsNum++;
                            rejected++;
                            continue;
                        }

                        // calculate Smith-Waterman alignment
                        Matcher::result_t res;
                        if (forward != NULL && ch.isIdentity == false && swMode == Matcher::SCORE_ONLY) {
                            res = Matcher::scoreOnlyResult(ch.dbKey, origQueryLen, swipeLengths[ch.swipeIdx], ch.isReverse, *forward, &evaluer);
                        } else {
                            char *dbSeqData = tdbr->getData(ch.dbId, thread_idx);
                            if (dbSeqData == NULL) {
                                Debug(Debug::ERROR) << "Sequence " << ch.dbKey << " is required in the prefiltering, but is not contained in the target sequence database!\nPlease check your database.\n";
                                EXIT(EXIT_FAILURE);
                            }
                            dbSeq.mapSequence(ch.dbId, ch.dbKey, dbSeqData, tdbr->getSeqLen(ch.dbId));
                            if (matcherQueryInit == false) {
                                matcher.initQuery(&qSeq);
                                matcherQueryInit = true;
                            }
                            res = matcher.getSWResult(&dbSeq, ch.diagonal, ch.isReverse, covMode, covThr, evalThr, swMode, seqIdMode, ch.isIdentity,
                                                      wrappedScoring, forward);
                        }
                        alignmentsNum++;

                        if (ch.isIdentity) {
                            // set coverage and seqid of identity
                            res.qcov = 1.0f;
                            res.dbcov = 1.0f;
                            res.seqId = 1.0f;
                        }

                        if (checkCriteria(res, ch.isIdentity, evalThr, seqIdThr, alnLenThr, covMode, covThr)) {
                            swResults.emplace_back(res);
                            passedNum++;
                            totalPassedNum++;
                            rejected = 0;
                        } else {
                            rejected++;
                        }
                    }
                }

                if (altAlignment > 0 && realign == false && wrappedScoring == false && swResults.empty() == false) {
                    if (matcherQueryInit == false) {
                        matcher.initQuery(&qSeq);
                        matcherQueryInit = true;
                    }
                    computeAlternativeAlignment(queryDbKey, qSeq, dbSeq, swResults, matcher, swipeAligner, swipeQueryInit, altBuf, exactSMin, covThr, evalThr, swMode, thread_idx);
                }

                if (swResults.size() > 1) {
                    SORT_SERIAL(swResults.begin(), swResults.end(), Matcher::compareHits);
                }

                std::vector<Matcher::result_t> *returnRes = &swResults;
                if (realign == true && *origData != '\0') {
                    realigner->initQuery(&qSeq);
                    int realignAccepted = 0;
                    for (size_t result = 0; result < swResults.size() && realignAccepted < realignMaxSeqs; result++) {
                        size_t dbId = tdbr->getId(swResults[result].dbKey);
                        char *dbSeqData = tdbr->getData(dbId, thread_idx);
                        if (dbSeqData == NULL) {
                            Debug(Debug::ERROR) << "Sequence " << swResults[result].dbKey <<" is required in the prefiltering, but is not contained in the target sequence database!\nPlease check your database.\n";
                            EXIT(EXIT_FAILURE);
                        }
                        dbSeq.mapSequence(dbId, swResults[result].dbKey, dbSeqData, tdbr->getSeqLen(dbId));

                        // recompute alignment boundaries (without changing evalue)
                        const bool isIdentity = (queryDbKey == swResults[result].dbKey && (includeIdentity || sameQTDB)) ? true : false;
                        Matcher::result_t res = realigner->getSWResult(&dbSeq, INT_MAX, false, covMode, realignCov, FLT_MAX, realignSwMode, seqIdMode, isIdentity);

                        const bool covOK = Util::hasCoverage(realignCov, covMode, res.qcov, res.dbcov);
                        if (covOK == true || isIdentity) {
                            res.score = swResults[result].score;
                            res.eval  = swResults[result].eval;
                            swRealignResults.emplace_back(res);
                            realignAccepted++;
                        }
                    }

                    if (altAlignment > 0) {
                        bool dummySwipeInit = false;
                        computeAlternativeAlignment(queryDbKey, qSeq, dbSeq, swRealignResults, *realigner, NULL, dummySwipeInit, altBuf, 0, realignCov, FLT_MAX, realignSwMode, thread_idx);
                    }

                    if (swRealignResults.size() > 1) {
                        SORT_SERIAL(swRealignResults.begin(), swRealignResults.end(), Matcher::compareHits);
                    }

                    returnRes = &swRealignResults;
                }

                if (lcaAlign == true && swRealignResults.size() > 0) {
                    Matcher::result_t& topHit = swRealignResults[0];
                    const DBKeyType topHitKey = topHit.dbKey;
                    size_t dbId = tdbr->getId(topHitKey);
                    char *qSeqData = tdbr->getData(dbId, thread_idx);
                    if (qSeqData == NULL) {
                        Debug(Debug::ERROR) << "Sequence " << topHitKey << " is required in the prefiltering, but is not contained in the target sequence database!\nPlease check your database.\n";
                        EXIT(EXIT_FAILURE);
                    }
                    qSeq.mapSequence(dbId, topHitKey, qSeqData + topHit.dbStartPos, topHit.dbEndPos - topHit.dbStartPos + 1);
                    realigner->initQuery(&qSeq);

                    const double topHitEval = topHit.eval;
                    swRealignResults.clear();

                    data = origData;
                    unsigned int rejected = 0;
                    while (*data != '\0' && rejected < maxReject) {
                        Util::parseKey(data, buffer);
                        const DBKeyType dbKey = Util::fast_atoi<DBKeyType>(buffer);
//                        size_t elements = Util::getWordsOfLine(data, words, 10);
//                        short diagonal = 0;
//                        bool isReverse = false;
//                        // Prefilter result (need to make this better)
//                        if (elements == 3) {
//                            hit_t hit = QueryMatcher::parsePrefilterHit(data);
//                            isReverse = reversePrefilterResult && (hit.prefScore < 0);
//                            diagonal = static_cast<short>(hit.diagonal);
//                        }
                        data = Util::skipLine(data);

                        dbId = tdbr->getId(dbKey);
                        char* dbSeqData = tdbr->getData(dbId, thread_idx);
                        if (dbSeqData == NULL) {
                            Debug(Debug::ERROR) << "Sequence " << dbKey << " is required in the prefiltering, but is not contained in the target sequence database!\nPlease check your database.\n";
                            EXIT(EXIT_FAILURE);
                        }
                        dbSeq.mapSequence(dbId, dbKey, dbSeqData, tdbr->getSeqLen(dbId));

                        Matcher::result_t res = realigner->getSWResult(&dbSeq, INT_MAX, false, covMode, realignCov, topHitEval, lcaSwMode, seqIdMode, false);

                        if (checkCriteria(res, false, topHitEval, seqIdThr, alnLenThr, covMode, realignCov)) {
                            swRealignResults.emplace_back(res);
                            rejected = 0;
                        } else {
                            rejected++;
                        }
                    }

                    if (swRealignResults.size() > 1) {
                        SORT_SERIAL(swRealignResults.begin(), swRealignResults.end(), Matcher::compareHits);
                    }

                    returnRes = &swRealignResults;
                }
                if(alignmentOutputMode == Parameters::ALIGNMENT_OUTPUT_CLUSTER) {
                    for (size_t result = 0; result < returnRes->size(); result++) {
                        alnResultsOutString.append(SSTR((*returnRes)[result].dbKey));
                        alnResultsOutString.push_back('\n');
                    }
                }else{
                    for (size_t result = 0; result < returnRes->size(); result++) {
                        size_t len = Matcher::resultToBuffer(buffer, (*returnRes)[result], addBacktrace);
                        alnResultsOutString.append(buffer, len);
                    }
                }
                dbw.writeData(alnResultsOutString.c_str(), alnResultsOutString.length(), queryDbKey, thread_idx);
                alnResultsOutString.clear();
                swResults.clear();
                swRealignResults.clear();
            }
            delete swipeAligner;
            if (realigner != NULL && realigner != &matcher) {
                delete realigner;
            }
            // only remap if we have more than one iteration and we are not at the last iteration
            if (i != (iterations - 1)) {
#pragma omp barrier
                if (thread_idx == 0) {
                    prefdbr->remapData();
                }
#pragma omp barrier
            }
        }
    }
    dbw.close(merge);

    Debug(Debug::INFO) << alignmentsNum << " alignments calculated\n";
    Debug(Debug::INFO) << totalPassedNum << " sequence pairs passed the thresholds";
    if (alignmentsNum > 0) {
        Debug(Debug::INFO) << " (" << ((float) totalPassedNum / (float) alignmentsNum) << " of overall calculated)";
    }
    Debug(Debug::INFO) << "\n";
    if (dbSize > 0) {
        size_t hits = totalPassedNum / dbSize;
        size_t hits_rest = totalPassedNum % dbSize;
        float hits_f = ((float) hits) + ((float) hits_rest) / (float) dbSize;
        Debug(Debug::INFO) << hits_f << " hits per query sequence\n";
    }
}

size_t Alignment::estimateHDDMemoryConsumption(int dbSize, int maxSeqs) {
    return 2 * (dbSize * maxSeqs * 21 * 1.75);
}

bool Alignment::checkCriteria(Matcher::result_t &res, bool isIdentity, double evalThr, double seqIdThr, int alnLenThr, int covMode, float covThr) {
    const bool evalOk = (res.eval <= evalThr); // -e
    const bool seqIdOK = (res.seqId >= seqIdThr); // --min-seq-id
    const bool covOK = Util::hasCoverage(covThr, covMode, res.qcov, res.dbcov);
    const bool alnLenOK = Util::hasAlignmentLength(alnLenThr, res.alnLength);

    // check first if it is identity
    if (isIdentity
        ||
        // general accaptance criteria
        ( evalOk   &&
          seqIdOK  &&
          covOK    &&
          alnLenOK
        )) {
        return true;
    } else {
        return false;
    }
}

static int computeExactMinScore(EvalueComputation &evaluer, double evalThr, size_t qLen) {
    if (evalThr <= 0.0 || evaluer.computeEvalue(0, qLen) <= evalThr) {
        return 0;
    }
    int s = std::max(1, evaluer.minScore(evalThr, qLen));
    while (s > 1 && evaluer.computeEvalue(s - 1, qLen) <= evalThr) s--;
    while (s < 1000000 && evaluer.computeEvalue(s, qLen) > evalThr) s++;
    return s;
}

static int maxProfileSubScore(const Sequence &qSeq) {
    if (!Parameters::isEqualDbtype(qSeq.getSequenceType(), Parameters::DBTYPE_HMM_PROFILE)) {
        return 0;
    }
    int maxScore = 0;
    const int8_t *pm = qSeq.profile_for_alignment;
    const size_t n = static_cast<size_t>(qSeq.L) * Sequence::PROFILE_AA_SIZE;
    for (size_t idx = 0; idx < n; ++idx) {
        if (pm[idx] > maxScore) maxScore = pm[idx];
    }
    return maxScore;
}

void Alignment::loadTargetSequence(Sequence &dbSeq, DBKeyType dbKey, int thread_idx) {
    size_t dbId = tdbr->getId(dbKey);
    char *dbSeqData = tdbr->getData(dbId, thread_idx);
    if (dbSeqData == NULL) {
        Debug(Debug::ERROR) << "Sequence " << dbKey << " is required in the prefiltering, but is not contained in the target sequence database!\nPlease check your database.\n";
        EXIT(EXIT_FAILURE);
    }
    dbSeq.mapSequence(dbId, dbKey, dbSeqData, tdbr->getSeqLen(dbId));
}

void Alignment::runAlternativeAlignments(Sequence &dbSeq, std::vector<Matcher::result_t> &swResults, Matcher &matcher,
                                         const s_align *fw, float covThr, double evalThr, int swMode, unsigned char xIndex) {
    for (int altAli = 0; altAli < altAlignment; altAli++) {
        Matcher::result_t res = matcher.getSWResult(&dbSeq, INT_MAX, false, covMode, covThr, evalThr, swMode, seqIdMode,
                                                    false, false, (altAli == 0) ? fw : NULL);
        if (res.dbEndPos == -1 || !checkCriteria(res, false, evalThr, seqIdThr, alnLenThr, covMode, covThr)) {
            break;
        }
        swResults.emplace_back(res);
        for (int pos = res.dbStartPos; pos <= res.dbEndPos; ++pos) {
            dbSeq.numSequence[pos] = xIndex;
        }
    }
}

void Alignment::computeAlternativeAlignment(DBKeyType queryDbKey, Sequence &qSeq, Sequence &dbSeq,
                                            std::vector<Matcher::result_t> &swResults, Matcher &matcher,
                                            SwipeAligner *swipeAligner, bool &swipeQueryInit,
                                            AltAliBuffers &altBuf,
                                            int exactSMin, float covThr, double evalThr, int swMode, int thread_idx) {
    const unsigned char xIndex = m->aa2num[static_cast<int>('X')];
    const size_t firstItResSize = swResults.size();
    const int maxQuerySubScore = (exactSMin > 0 && correlationScoreWeight == 0.0f) ? maxProfileSubScore(qSeq) : 0;

    std::vector<size_t> &candIndices = altBuf.candIndices;
    candIndices.clear();
    if (candIndices.capacity() < firstItResSize) {
        candIndices.reserve(firstItResSize);
    }
    for (size_t i = 0; i < firstItResSize; ++i) {
        const bool isIdentity = (queryDbKey == swResults[i].dbKey && (includeIdentity || sameQTDB));
        if (isIdentity || swResults[i].dbEndPos == -1) {
            continue;
        }
        if (maxQuerySubScore > 0) {
            int unmasked = swResults[i].dbStartPos + std::max(0, static_cast<int>(swResults[i].dbLen) - 1 - swResults[i].dbEndPos);
            if (static_cast<int64_t>(unmasked) * maxQuerySubScore < exactSMin) {
                continue;
            }
        }
        candIndices.push_back(i);
    }

    const size_t minSwipeBatch = (swipeAligner != NULL) ? SwipeAligner::minBatchSize() : SIZE_MAX;
    if (swipeAligner != NULL && candIndices.size() >= minSwipeBatch && exactSMin > 0) {
        if (swipeQueryInit == false) {
            swipeAligner->initQuery(&qSeq);
            swipeQueryInit = true;
        }
        std::vector<unsigned char> &maskedBuf = altBuf.maskedBuf;
        std::vector<size_t> &maskedOffsets = altBuf.maskedOffsets;
        std::vector<int> &maskedLens = altBuf.maskedLens;
        std::vector<const unsigned char *> &ptrs = altBuf.ptrs;
        std::vector<s_align> &fwd = altBuf.fwd;
        if (maskedOffsets.capacity() < 512) {
            maskedOffsets.reserve(512);
            maskedLens.reserve(512);
            ptrs.reserve(512);
            fwd.reserve(512);
        }

        for (size_t base = 0; base < candIndices.size(); base += 512) {
            size_t end = std::min(candIndices.size(), base + 512);
            size_t cnt = end - base;
            maskedBuf.clear();
            maskedOffsets.clear();
            maskedLens.clear();
            for (size_t k = base; k < end; ++k) {
                const Matcher::result_t &orig = swResults[candIndices[k]];
                loadTargetSequence(dbSeq, orig.dbKey, thread_idx);
                size_t off = maskedBuf.size();
                maskedOffsets.push_back(off);
                maskedLens.push_back(dbSeq.L);
                maskedBuf.insert(maskedBuf.end(), dbSeq.numSequence, dbSeq.numSequence + dbSeq.L);
                int mStart = std::max(0, orig.dbStartPos);
                int mEnd = std::min(dbSeq.L - 1, orig.dbEndPos);
                for (int pos = mStart; pos <= mEnd; ++pos) {
                    maskedBuf[off + pos] = xIndex;
                }
            }
            ptrs.resize(cnt);
            for (size_t k = 0; k < cnt; ++k) {
                ptrs[k] = maskedBuf.data() + maskedOffsets[k];
            }
            fwd.resize(cnt);
            swipeAligner->alignForward(cnt, ptrs.data(), maskedLens.data(), fwd.data(), exactSMin);

            for (size_t k = 0; k < cnt; ++k) {
                const s_align *fw = (fwd[k].word < 2) ? &fwd[k] : NULL;
                if (fw != NULL && static_cast<int>(fw->score1) < exactSMin) {
                    continue;
                }
                const Matcher::result_t &orig = swResults[candIndices[base + k]];
                loadTargetSequence(dbSeq, orig.dbKey, thread_idx);
                int mStart = std::max(0, orig.dbStartPos);
                int mEnd = std::min(dbSeq.L - 1, orig.dbEndPos);
                for (int pos = mStart; pos <= mEnd; ++pos) {
                    dbSeq.numSequence[pos] = xIndex;
                }
                runAlternativeAlignments(dbSeq, swResults, matcher, fw, covThr, evalThr, swMode, xIndex);
            }
        }
        return;
    }

    for (size_t i = 0; i < candIndices.size(); i++) {
        const Matcher::result_t &orig = swResults[candIndices[i]];
        loadTargetSequence(dbSeq, orig.dbKey, thread_idx);
        for (int pos = orig.dbStartPos; pos <= orig.dbEndPos; ++pos) {
            dbSeq.numSequence[pos] = xIndex;
        }
        runAlternativeAlignments(dbSeq, swResults, matcher, NULL, covThr, evalThr, swMode, xIndex);
    }
}
