#include "Parameters.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "FileUtil.h"
#include "Util.h"
#include "BacktraceTranslator.h"
#include "EvalueComputation.h"
#include "CompressedA3M.h"
#include "Sequence.h"
#include "SubstitutionMatrix.h"
#include "MultipleAlignment.h"
#include "MsaFilter.h"
#include "PSSMCalculator.h"
#include "FastSort.h"
#include "IntervalArray.h"
#include "IndexReader.h"
#include "ClusterDelta.h"
#include "Masker.h"

#include <stack>
#include <map>

#ifdef OPENMP
#include <omp.h>
#endif

void rescoreResultByBacktrace(Matcher::result_t &result, Sequence &qSeq, Sequence &tSeq, SubstitutionMatrix &subMat, const float *compositionBias, int gapOpen, int gapExtend) {
    int maxScore = 0;
    int maxBtStart = 0;
    int maxBtEnd = -1;
    int maxQStart = result.qStartPos;
    int maxQEnd = result.qStartPos;
    int maxTStart = result.dbStartPos;
    int maxTEnd = result.dbStartPos;
    int maxIdentities = 0;

    int minBtPos = -1;
    int minQPos = result.qStartPos - 1;
    int minTPos = result.dbStartPos - 1;
    int qPos = result.qStartPos;
    int tPos = result.dbStartPos;
    int score = 0;
    char lastState = '\0';
    int identities = 0;
    const bool isQueryProf = Parameters::isEqualDbtype(qSeq.getSeqType(), Parameters::DBTYPE_HMM_PROFILE);
    const bool isTargetProf = Parameters::isEqualDbtype(tSeq.getSeqType(), Parameters::DBTYPE_HMM_PROFILE);

    for (size_t i = 0; i < result.backtrace.size(); ++i) {
        char state = result.backtrace[i];
        if (state == 'M') {
            if (isTargetProf) {
                score += tSeq.profile_for_alignment[qSeq.numSequence[qPos] * tSeq.L + tPos];
            } else if (isQueryProf) {
                score += qSeq.profile_for_alignment[tSeq.numSequence[tPos] * qSeq.L + qPos];
            } else {
                score += subMat.subMatrix[qSeq.numSequence[qPos]][tSeq.numSequence[tPos]];
                if (compositionBias != NULL) {
                    score += static_cast<short>((compositionBias[qPos] < 0.0f) ? (compositionBias[qPos] - 0.5f) : (compositionBias[qPos] + 0.5f));
                }
            }
            identities += (qSeq.numSequence[qPos] == tSeq.numSequence[tPos]) ? 1 : 0;
        } else if (state == 'I') {
            score -= (lastState == 'I') ? gapExtend : gapOpen;
        } else if (state == 'D') {
            score -= (lastState == 'D') ? gapExtend : gapOpen;
        }
        if (score <= 0) {
            score = 0;
            identities = 0;
            minBtPos = static_cast<int>(i);
            minQPos = (state == 'D') ? qPos - 1 : qPos;
            minTPos = (state == 'I') ? tPos - 1 : tPos;
            lastState = '\0';
        } else {
            if (score > maxScore) {
                maxScore = score;
                maxIdentities = identities;
                maxBtStart = minBtPos + 1;
                maxBtEnd = static_cast<int>(i);
                maxQStart = minQPos + 1;
                maxQEnd = qPos;
                maxTStart = minTPos + 1;
                maxTEnd = tPos;
            }
            lastState = state;
        }
        qPos += (state == 'M' || state == 'I') ? 1 : 0;
        tPos += (state == 'M' || state == 'D') ? 1 : 0;
    }
    if (maxBtEnd >= maxBtStart) {
        result.qStartPos = maxQStart;
        result.qEndPos = maxQEnd;
        result.dbStartPos = maxTStart;
        result.dbEndPos = maxTEnd;
        result.alnLength = static_cast<unsigned int>(maxBtEnd - maxBtStart + 1);
        result.backtrace = result.backtrace.substr(maxBtStart, result.alnLength);
        result.qcov = SmithWaterman::computeCov(result.qStartPos, result.qEndPos, result.qLen);
        result.dbcov = SmithWaterman::computeCov(result.dbStartPos, result.dbEndPos, result.dbLen);
    } else {
        result.alnLength = 0;
        result.backtrace.clear();
        result.qcov = 0.0f;
        result.dbcov = 0.0f;
    }
    result.score = maxScore;
    result.seqId = maxIdentities;
}

static int rescoreResultByRepresentative(
    const Matcher::result_t &result, const std::vector<int> &bCols,
    const Sequence &aSeq, const Sequence &bSeq,
    const SubstitutionMatrix &subMat, const float *compositionBias,
    int gapOpen, int gapExtend
) {
    const bool isQueryProf = Parameters::isEqualDbtype(aSeq.getSequenceType(), Parameters::DBTYPE_HMM_PROFILE);
    const bool isBProf = Parameters::isEqualDbtype(bSeq.getSequenceType(), Parameters::DBTYPE_HMM_PROFILE);
    const unsigned char *bNum = isBProf ? bSeq.numConsensusSequence : bSeq.numSequence;
    const int qLen = aSeq.L;
    int qPos = result.qStartPos;
    int score = 0;
    char lastState = '\0';
    for (size_t i = 0; i < result.backtrace.size(); ++i) {
        char state = result.backtrace[i];
        if (state == 'M') {
            int bp = bCols[i];
            if (qPos >= 0 && qPos < qLen && bp >= 0 && bp < bSeq.L) {
                unsigned char baa = bNum[bp];
                if (isQueryProf) {
                    if (baa < Sequence::PROFILE_AA_SIZE) {
                        score += aSeq.profile_for_alignment[baa * qLen + qPos];
                    }
                } else if (baa < subMat.alphabetSize) {
                    score += subMat.subMatrix[aSeq.numSequence[qPos]][baa];
                    if (compositionBias != NULL) {
                        score += static_cast<short>((compositionBias[qPos] < 0.0f) ? (compositionBias[qPos] - 0.5f) : (compositionBias[qPos] + 0.5f));
                    }
                }
            }
            qPos++;
        } else if (state == 'I') {
            score -= (lastState == 'I') ? gapExtend : gapOpen;
            qPos++;
        } else if (state == 'D') {
            score -= (lastState == 'D') ? gapExtend : gapOpen;
        }
        lastState = state;
    }
    return std::max(0, score);
}

int expandaln(int argc, const char **argv, const Command& command, bool returnAlnRes) {
    Parameters &par = Parameters::getInstance();
    // default for expand2profile to filter MSA
    par.filterMsa = 1;
    par.parseParameters(argc, argv, command, true, 0, 0);

    std::vector<std::string> qid_str_vec = Util::split(par.qid, ",");
    std::vector<int> qid_vec;
    for (size_t qid_idx = 0; qid_idx < qid_str_vec.size(); qid_idx++) {
        float qid_float = strtod(qid_str_vec[qid_idx].c_str(), NULL);
        qid_vec.push_back(static_cast<int>(qid_float*100));
    }
    std::sort(qid_vec.begin(), qid_vec.end());

    const bool isRepRescore = (par.expansionMode == Parameters::EXPAND_RESCORE_REPRESENTATIVE);
    const bool isLocalRescore = (par.expansionMode == Parameters::EXPAND_RESCORE_BACKTRACE);
    const bool filterBc = par.expandFilterClusters;
    const bool needASeq = (returnAlnRes == false || isLocalRescore || isRepRescore);
    const bool needCSeq = (returnAlnRes == false || filterBc || isLocalRescore);

    DBReader<DBKeyType> aReader(par.db1.c_str(), par.db1Index.c_str(), par.threads,
                                needASeq ? (DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA) : DBReader<DBKeyType>::USE_INDEX);
    aReader.open(DBReader<DBKeyType>::NOSORT);
    const int aSeqDbType = aReader.getDbtype();
    if (needASeq && par.preloadMode != Parameters::PRELOAD_MODE_MMAP) {
        aReader.readMmapedDataInMemory();
    }

    DBReader<DBKeyType> *resultAbReader = new DBReader<DBKeyType>(par.db3.c_str(), par.db3Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
    resultAbReader->open(DBReader<DBKeyType>::LINEAR_ACCCESS);

    const bool isIndexDb = Parameters::isEqualDbtype(FileUtil::parseDbType(par.db2.c_str()), Parameters::DBTYPE_INDEX_DB);

    DBReader<DBKeyType> *cReader = NULL;
    IndexReader *cReaderIdx = NULL;
    DBReader<DBKeyType> *bRepReader = NULL;
    IndexReader *bRepReaderIdx = NULL;
    DBReader<DBKeyType> *resultBcReader = NULL;
    IndexReader *resultBcReaderIdx = NULL;
    if (isIndexDb) {
        bool touch = (par.preloadMode != Parameters::PRELOAD_MODE_MMAP);
        cReaderIdx = new IndexReader(par.db2, needCSeq ? par.threads : 1,
                                     IndexReader::SRC_SEQUENCES,
                                     (needCSeq && touch) ? (IndexReader::PRELOAD_INDEX | IndexReader::PRELOAD_DATA) : 0,
                                     needCSeq ? (DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA) : DBReader<DBKeyType>::USE_INDEX);
        cReader = cReaderIdx->sequenceReader;
        if (isRepRescore) {
            bRepReaderIdx = new IndexReader(par.db2, par.threads,
                                            IndexReader::SEQUENCES,
                                            (touch) ? (IndexReader::PRELOAD_INDEX | IndexReader::PRELOAD_DATA) : 0,
                                            DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA, "",
                                            cReaderIdx->index);
            bRepReader = bRepReaderIdx->sequenceReader;
        }
        DBReader<DBKeyType> *sharedIndex = (par.db2 == par.db4) ? cReaderIdx->index : NULL;
        bool touchBc = touch && !(sharedIndex != NULL && needCSeq && ClusterDelta::Reader::hasClusterDelta(sharedIndex));
        resultBcReaderIdx = new IndexReader(par.db4, par.threads,
                                            IndexReader::ALIGNMENTS,
                                            (touchBc) ? (IndexReader::PRELOAD_INDEX | IndexReader::PRELOAD_DATA) : 0,
                                            DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA, "",
                                            sharedIndex);
        resultBcReader = resultBcReaderIdx->sequenceReader;
    } else {
        if (needCSeq || isRepRescore) {
            cReader = new DBReader<DBKeyType>(par.db2.c_str(), par.db2Index.c_str(), par.threads,
                                              needCSeq ? (DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA) : DBReader<DBKeyType>::USE_INDEX);
            cReader->open(DBReader<DBKeyType>::NOSORT);
            if (needCSeq && par.preloadMode != Parameters::PRELOAD_MODE_MMAP) {
                cReader->readMmapedDataInMemory();
            }
        }

        resultBcReader = new DBReader<DBKeyType>(par.db4.c_str(), par.db4Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        resultBcReader->open(DBReader<DBKeyType>::NOSORT);
        if (par.preloadMode != Parameters::PRELOAD_MODE_MMAP) {
            resultBcReader->readMmapedDataInMemory();
        }
    }
    const ClusterDelta::Reader *deltaBcReader = resultBcReader->getDeltaReader();

    const int cSeqDbType = (cReader != NULL) ? cReader->getDbtype() : FileUtil::parseDbType(par.db2.c_str());
    const int bRepDbType = (bRepReader != NULL) ? bRepReader->getDbtype() : cSeqDbType;
    if (Parameters::isEqualDbtype(aSeqDbType, Parameters::DBTYPE_HMM_PROFILE) && Parameters::isEqualDbtype(cSeqDbType, Parameters::DBTYPE_HMM_PROFILE)) {
        Debug(Debug::ERROR) << "Profile-profile is currently not supported\n";
        return EXIT_FAILURE;
    }

    size_t localThreads = 1;
#ifdef OPENMP
    localThreads = std::max(std::min((size_t)par.threads, resultAbReader->getSize()), (size_t)1);
#endif

    int dbType = Parameters::DBTYPE_ALIGNMENT_RES;
    if (returnAlnRes == false) {
        dbType = Parameters::DBTYPE_HMM_PROFILE;
        if (par.pcmode == Parameters::PCMODE_CONTEXT_SPECIFIC) {
            dbType = DBReader<DBKeyType>::setExtendedDbtype(dbType, Parameters::DBTYPE_EXTENDED_CONTEXT_PSEUDO_COUNTS);
        }
    } else {
        dbType = DBReader<DBKeyType>::setExtendedDbtype(dbType, Parameters::DBTYPE_EXTENDED_INDEX_NEED_SRC);
    }
    DBWriter writer(par.db5.c_str(), par.db5Index.c_str(), localThreads, par.compressed, dbType);
    writer.open();

    BacktraceTranslator translator;
    SubstitutionMatrix subMat(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, par.scoreBias);

    EvalueComputation *evaluer = NULL;
    if (isLocalRescore || isRepRescore) {
        evaluer = new EvalueComputation(cReader->getAminoAcidDBSize(), &subMat, par.gapOpen.values.aminoacid(), par.gapExtend.values.aminoacid());
    }
    const bool useCompBias = (isLocalRescore || isRepRescore)
                             && par.compBiasCorrection == true
                             && Parameters::isEqualDbtype(aSeqDbType, Parameters::DBTYPE_AMINO_ACIDS);
    Debug::Progress progress(resultAbReader->getSize());
#pragma omp parallel num_threads(localThreads)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif

        const size_t aMaxSeqLen = aReader.getMaxSeqLen();
        const size_t cMaxSeqLen = needCSeq ? cReader->getMaxSeqLen() : 0;
        const size_t msaMaxSeqLen = filterBc ? std::max(aMaxSeqLen, cMaxSeqLen) : aMaxSeqLen;
        Sequence aSeq(needASeq ? aMaxSeqLen : 1, aSeqDbType, &subMat, 0, false, par.compBiasCorrection);
        Sequence cSeq(needCSeq ? cMaxSeqLen : 1, cSeqDbType, &subMat, 0, false, false);
        Sequence *bSeq = NULL;
        if (filterBc) {
            bSeq = new Sequence(cMaxSeqLen, cSeqDbType, &subMat, 0, false, false);
        }
        Sequence* bRepSeq = NULL;
        if (bRepReader != NULL) {
            bRepSeq = new Sequence(bRepReader->getMaxSeqLen(), bRepDbType, &subMat, 0, false, false);
        }

        MultipleAlignment *aligner = NULL;
        MsaFilter *filter = NULL;
        PSSMCalculator *calculator = NULL;
        Masker *masker = NULL;
        std::vector<std::vector<unsigned char>> seqSet;
        std::vector<std::vector<unsigned char>> subSeqSet;
        std::string result;

        if (returnAlnRes == false || filterBc) {
            aligner = new MultipleAlignment(msaMaxSeqLen, &subMat);
            if (par.filterMsa || filterBc) {
                filter = new MsaFilter(msaMaxSeqLen, 300, &subMat, par.gapOpen.values.aminoacid(), par.gapExtend.values.aminoacid());
            }
            subSeqSet.reserve(300);
        }

        if (returnAlnRes == false) {
            // TODO: is this right?
            calculator = new PSSMCalculator(
                &subMat, aMaxSeqLen, 300, par.pcmode, par.pca, par.pcb
#ifdef GAP_POS_SCORING
                , par.gapOpen.values.aminoacid()
                , par.gapPseudoCount
#endif
            );
            if (par.maskProfile == true) {
                masker = new Masker(subMat);
            }
            result.reserve(aMaxSeqLen * Sequence::PROFILE_READIN_SIZE);
            seqSet.reserve(300);
        }

        size_t compBufferSize = (aMaxSeqLen + 1) * sizeof(float);
        float *compositionBias = NULL;
        if (useCompBias) {
            compositionBias = (float*)malloc(compBufferSize);
            memset(compositionBias, 0, compBufferSize);
        }

        char buffer[1024 + 32768*4];

        std::vector<Matcher::result_t> resultsBc;
        resultsBc.reserve(300);
        std::vector<ClusterDelta::DecodedMember> deltaMembers;
        std::vector<std::pair<DBKeyType, size_t>> deltaSeqLookup;
        std::vector<int> bCols;
        if (isRepRescore) {
            bCols.reserve(par.maxSeqLen + 1);
        }

        Matcher::result_t resultAc;
        resultAc.backtrace.reserve(par.maxSeqLen + 1);
        std::map<DBKeyType, IntervalArray *> interval;
        std::stack<IntervalArray *> intervalBuffer;
        std::vector<Matcher::result_t> resultsAc;
        resultsAc.reserve(1000);

#pragma omp for schedule(dynamic, 10)
        for (size_t i = 0; i < resultAbReader->getSize(); ++i) {
            progress.updateProgress();

            DBKeyType queryKey = resultAbReader->getDbKey(i);

            if (needASeq) {
                size_t aSeqId = aReader.getId(queryKey);
                aSeq.mapSequence(aSeqId, queryKey, aReader.getData(aSeqId, thread_idx), aReader.getSeqLen(aSeqId));
            }

            if (useCompBias) {
                if ((size_t)aSeq.L >= compBufferSize / sizeof(float)) {
                    compBufferSize = (size_t)aSeq.L * 2 * sizeof(float);
                    compositionBias = (float*)realloc(compositionBias, compBufferSize);
                    memset(compositionBias, 0, compBufferSize);
                }
                SubstitutionMatrix::calcLocalAaBiasCorrection(&subMat, aSeq.numSequence, aSeq.L, compositionBias, par.compBiasCorrectionScale);
            }

            char *data = resultAbReader->getData(i, thread_idx);
            while (*data != '\0') {
                Matcher::result_t resultAb = Matcher::parseAlignmentRecord(data, false);
                data = Util::skipLine(data);
                if(returnAlnRes == false && resultAb.eval > par.evalProfile){
                    continue;
                }
                if (resultAb.backtrace.empty()) {
                    Debug(Debug::ERROR) << "Alignment must contain a backtrace\n";
                    EXIT(EXIT_FAILURE);
                }

                DBKeyType bResKey = resultAb.dbKey;
                size_t bResId = resultBcReader->getId(bResKey);
                if (bResId == DB_ENTRY_NOT_FOUND) {
                    Debug(Debug::WARNING) << "Missing alignments for sequence " << bResKey << "\n";
                    continue;
                }
                if (deltaBcReader != NULL) {
                    deltaBcReader->decodeCluster(bResId, true, false, thread_idx, deltaMembers, needCSeq);
                    resultsBc.clear();
                    resultsBc.reserve(deltaMembers.size());
                    for (size_t k = 0; k < deltaMembers.size(); ++k) {
                        ClusterDelta::DecodedMember &m = deltaMembers[k];
                        float qcov = m.hasAln ? SmithWaterman::computeCov(m.qStart, m.qEnd, m.qLen) : 0.0f;
                        float dbcov = m.hasAln ? SmithWaterman::computeCov(m.tStart, m.tEnd, m.tLen) : 0.0f;
                        unsigned int alnLen = m.hasAln ? static_cast<unsigned int>(m.backtrace.size()) : 0;
                        resultsBc.emplace_back(m.cKey, m.score, qcov, dbcov, m.seqId, m.evalue, alnLen,
                                               m.qStart, m.qEnd, m.qLen, m.tStart, m.tEnd, m.tLen,
                                               m.hasAln ? std::move(m.backtrace) : std::string());
                    }
                } else {
                    Matcher::readAlignmentResults(resultsBc, resultBcReader->getData(bResId, thread_idx), false);
                }
                const bool needDeltaSeqLookup = (deltaBcReader != NULL && filterBc && (returnAlnRes == false || isLocalRescore));
                if (filterBc) {
                    bool hasRep = false;
                    size_t repIdx = 0;
                    for (size_t k = 0; k < resultsBc.size(); ++k) {
                        Matcher::result_t &resultBc = resultsBc[k];
                        if (resultBc.backtrace.size() == 0) {
                            Debug(Debug::ERROR) << "Alignment must contain a backtrace\n";
                            EXIT(EXIT_FAILURE);
                        }
                        if (hasRep == false && resultBc.seqId == 1.0 && resultBc.qcov == 1.0) {
                            if (deltaBcReader != NULL) {
                                bSeq->mapSequence(k, resultBc.dbKey, deltaMembers[k].seq.c_str(), deltaMembers[k].seq.size());
                            } else {
                                DBKeyType bSeqKey = resultBc.dbKey;
                                size_t bSeqId = cReader->getId(bSeqKey);
                                if (bSeqId == DB_ENTRY_NOT_FOUND) {
                                    Debug(Debug::ERROR) << "Invalid representative sequence key " << bSeqKey << ".\n";
                                    EXIT(EXIT_FAILURE);
                                }
                                bSeq->mapSequence(bSeqId, bSeqKey, cReader->getData(bSeqId, thread_idx), cReader->getSeqLen(bSeqId));
                            }
                            hasRep = true;
                            repIdx = k;
                        } else {
                            if (deltaBcReader != NULL) {
                                cSeq.mapSequence(k, resultBc.dbKey, deltaMembers[k].seq.c_str(), deltaMembers[k].seq.size());
                            } else {
                                DBKeyType cSeqKey = resultBc.dbKey;
                                size_t cSeqId = cReader->getId(cSeqKey);
                                if (cSeqId == DB_ENTRY_NOT_FOUND) {
                                    Debug(Debug::ERROR) << "Invalid target sequence key " << cSeqKey << ".\n";
                                    EXIT(EXIT_FAILURE);
                                }
                                cSeq.mapSequence(cSeqId, cSeqKey, cReader->getData(cSeqId, thread_idx), cReader->getSeqLen(cSeqId));
                            }
                            subSeqSet.emplace_back(cSeq.numSequence, cSeq.numSequence + cSeq.L);
                        }
                    }
                    if (needDeltaSeqLookup) {
                        deltaSeqLookup.clear();
                        deltaSeqLookup.reserve(deltaMembers.size());
                        for (size_t k = 0; k < deltaMembers.size(); ++k) {
                            deltaSeqLookup.emplace_back(deltaMembers[k].cKey, k);
                        }
                        std::sort(deltaSeqLookup.begin(), deltaSeqLookup.end());
                    }
                    if (hasRep == true) {
                        Matcher::result_t query = resultsBc[repIdx];
                        resultsBc.erase(resultsBc.begin() + repIdx);
                        MultipleAlignment::MSAResult res = aligner->computeMSA(bSeq, subSeqSet, resultsBc, true);
                        filter->filter(res, resultsBc, (int)(par.covMSAThr * 100), qid_vec, par.qsc, (int)(par.filterMaxSeqId * 100), par.Ndiff, par.filterMinEnable);
                        resultsBc.insert(resultsBc.begin(), query);
                        MultipleAlignment::deleteMSA(&res);
                    } else {
                        Debug(Debug::WARNING) << "Could not find representative sequence for filtering for cluster " << bResKey << "\n";
                    }
                    subSeqSet.clear();
                }
                bool hasBRep = false;
                if (isRepRescore && bRepReader != NULL) {
                    size_t bRepId = bRepReader->getId(bResKey);
                    if (bRepId != DB_ENTRY_NOT_FOUND) {
                        bRepSeq->mapSequence(bRepId, bResKey, bRepReader->getData(bRepId, thread_idx), bRepReader->getSeqLen(bRepId));
                        hasBRep = true;
                    }
                }
                for (size_t k = 0; k < resultsBc.size(); ++k) {
                    Matcher::result_t &resultBc = resultsBc[k];
                    if (resultBc.backtrace.size() == 0) {
                        Debug(Debug::ERROR) << "Alignment must contain a backtrace\n";
                        EXIT(EXIT_FAILURE);
                    }
                    translator.translateResult(resultAb, resultBc, resultAc, isRepRescore ? &bCols : NULL);

                    if (resultAc.backtrace.size() == 0) {
                        continue;
                    }

                    if (Util::canBeCovered(par.covThr, par.covMode, resultAc.qLen, resultAc.dbLen) == false) {
                        continue;
                    }

                    DBKeyType cSeqKey = resultBc.dbKey;
                    // A single target sequence can cover a query region just a single time
                    std::map<DBKeyType, IntervalArray *>::iterator it = interval.find(cSeqKey);
                    if (it != interval.end() && it->second->doesOverlap(resultAc.qStartPos, resultAc.qEndPos)) {
                        continue;
                    }
                    if (returnAlnRes == false || isLocalRescore) {
                        if (deltaBcReader != NULL) {
                            size_t mIdx = k;
                            if (needDeltaSeqLookup) {
                                auto lit = std::lower_bound(deltaSeqLookup.begin(), deltaSeqLookup.end(),
                                                            std::make_pair(cSeqKey, static_cast<size_t>(0)));
                                if (lit == deltaSeqLookup.end() || lit->first != cSeqKey) {
                                    Debug(Debug::ERROR) << "Invalid target sequence key " << cSeqKey << ".\n";
                                    EXIT(EXIT_FAILURE);
                                }
                                mIdx = lit->second;
                            }
                            cSeq.mapSequence(mIdx, cSeqKey, deltaMembers[mIdx].seq.c_str(), deltaMembers[mIdx].seq.size());
                        } else {
                            size_t cSeqId = cReader->getId(cSeqKey);
                            if (cSeqId == DB_ENTRY_NOT_FOUND) {
                                Debug(Debug::ERROR) << "Invalid target sequence key " << cSeqKey << ".\n";
                                EXIT(EXIT_FAILURE);
                            }
                            cSeq.mapSequence(cSeqId, cSeqKey, cReader->getData(cSeqId, thread_idx), cReader->getSeqLen(cSeqId));
                        }
                    }
                    if (isLocalRescore) {
                        rescoreResultByBacktrace(resultAc, aSeq, cSeq, subMat, compositionBias, par.gapOpen.values.aminoacid(), par.gapExtend.values.aminoacid());
                        if (resultAc.backtrace.empty()) {
                            continue;
                        }
                        if (it != interval.end() && it->second->doesOverlap(resultAc.qStartPos, resultAc.qEndPos)) {
                            continue;
                        }
                        resultAc.eval = evaluer->computeEvalue(resultAc.score, aSeq.L);
                        resultAc.score = static_cast<int>(evaluer->computeBitScore(resultAc.score) + 0.5);
                        resultAc.seqId = Util::computeSeqId(par.seqIdMode, resultAc.seqId, aSeq.L, cSeq.L, resultAc.backtrace.size());
                    } else if (isRepRescore) {
                        int rawScore = hasBRep
                            ? rescoreResultByRepresentative(resultAc, bCols, aSeq, *bRepSeq, subMat, compositionBias,
                                                            par.gapOpen.values.aminoacid(), par.gapExtend.values.aminoacid())
                            : static_cast<int>(evaluer->computeRawScoreFromBitScore(
                                resultAb.score * std::min(1.0, static_cast<double>(resultAc.backtrace.size()) / std::max<size_t>(1, resultAb.backtrace.size()))));
                        resultAc.eval = evaluer->computeEvalue(rawScore, aSeq.L);
                        resultAc.score = static_cast<int>(evaluer->computeBitScore(rawScore) + 0.5);
                        resultAc.seqId = resultAb.seqId * resultBc.seqId + (1.0f - resultAb.seqId) * (1.0f - resultBc.seqId) * 0.055f;
                    } else {
                        resultAc.eval = resultAb.eval;
                        resultAc.score = resultAb.score;
                        resultAc.seqId = resultAb.seqId;
                    }
                    float queryCov = SmithWaterman::computeCov(resultAc.qStartPos, resultAc.qEndPos, resultAc.qLen);
                    float targetCov = SmithWaterman::computeCov(resultAc.dbStartPos, resultAc.dbEndPos, resultAc.dbLen);
                    bool hasCov = Util::hasCoverage(par.covThr, par.covMode, queryCov, targetCov);
                    bool hasSeqId = resultAc.seqId >= (par.seqIdThr - std::numeric_limits<float>::epsilon());
                    bool hasEvalue = (resultAc.eval <= par.evalThr);
                    bool hasAlnLen = (static_cast<int>(resultAc.alnLength) >= par.alnLenThr);
                    if (hasCov && hasSeqId && hasEvalue && hasAlnLen) {
                        if (returnAlnRes == false) {
                            seqSet.emplace_back(cSeq.numSequence, cSeq.numSequence + cSeq.L);
                        }
                        resultsAc.emplace_back(resultAc);
                        if (it != interval.end()) {
                            it->second->insert(resultAc.qStartPos, resultAc.qEndPos);
                        } else {
                            IntervalArray* tmp;
                            if (intervalBuffer.size() == 0) {
                                tmp = new IntervalArray();
                            } else {
                                tmp = intervalBuffer.top();
                                intervalBuffer.pop();
                            }
                            tmp->insert(resultAc.qStartPos, resultAc.qEndPos);
                            interval.insert(std::make_pair(cSeqKey, tmp));
                        }
                    }
                }
                resultsBc.clear();
            }
            for (std::map<DBKeyType, IntervalArray *>::iterator it = interval.begin(); it != interval.end(); ++it) {
                it->second->reset();
                intervalBuffer.push(it->second);
            }
            interval.clear();

            if (returnAlnRes) {
                //SORT_SERIAL(resultsAc.begin(), resultsAc.end(), Matcher::compareHits);
                writer.writeStart(thread_idx);
                for (size_t j = 0; j < resultsAc.size(); ++j) {
                    size_t len = Matcher::resultToBuffer(buffer, resultsAc[j], true, true);
                    writer.writeAdd(buffer, len, thread_idx);
                }
                writer.writeEnd(queryKey, thread_idx);
                resultsAc.clear();
            } else {
                MultipleAlignment::MSAResult res = aligner->computeMSA(&aSeq, seqSet, resultsAc, true);
                resultsAc.clear();
                size_t filteredSetSize = par.filterMsa == true ?
                                         filter->filter(res.setSize, res.centerLength,
                                                        (int)(par.covMSAThr * 100),
                                                        qid_vec, par.qsc,
                                                        (int)(par.filterMaxSeqId * 100), par.Ndiff, par.filterMinEnable,
                                                        (const char **) res.msaSequence, true)
                                         : res.setSize;
                PSSMCalculator::Profile pssmRes = calculator->computePSSMFromMSA(filteredSetSize, aSeq.L, (const char **) res.msaSequence, par.wg, 0.0);
                if (par.maskProfile == true) {
                    masker->maskPssm(aSeq, par.maskProb, pssmRes);
                }
                pssmRes.toBuffer(aSeq, subMat, result);
                writer.writeData(result.c_str(), result.length(), queryKey, thread_idx);
                result.clear();
                MultipleAlignment::deleteMSA(&res);
                seqSet.clear();
            }
        }
        if (compositionBias != NULL) {
            free(compositionBias);
        }
        if (aligner != NULL) {
            delete aligner;
        }
        if (filter != NULL) {
            delete filter;
        }
        if (returnAlnRes == false) {
            delete calculator;
            delete masker;
        }
        while(intervalBuffer.size()){
            delete intervalBuffer.top();
            intervalBuffer.pop();
        }
        if (bSeq != NULL) {
            delete bSeq;
        }
        if (bRepSeq != NULL) {
            delete bRepSeq;
        }
    }

    writer.close(returnAlnRes == false);
    if (evaluer != NULL) {
        delete evaluer;
    }
    if (bRepReaderIdx != NULL) {
        delete bRepReaderIdx;
    }
    if (resultBcReaderIdx == NULL) {
        resultBcReader->close();
        delete resultBcReader;
    } else {
        delete resultBcReaderIdx;
    }
    if (cReaderIdx != NULL) {
        delete cReaderIdx;
    } else if (cReader != NULL) {
        cReader->close();
        delete cReader;
    }
    resultAbReader->close();
    delete resultAbReader;
    aReader.close();

    return EXIT_SUCCESS;
}

int expandaln(int argc, const char **argv, const Command& command) {
    return expandaln(argc, argv, command, true);
}

int expand2profile(int argc, const char **argv, const Command& command) {
    return expandaln(argc, argv, command, false);
}
