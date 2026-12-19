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
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <memory>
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

static bool buildReduced11LutFromSubMat(const BaseMatrix *subMat, uint8_t outLut[20]) {
    if (subMat == nullptr || subMat->alphabetSize != 21 || subMat->num2aa == nullptr) {
        return false;
    }
    for (int aaIdx = 0; aaIdx < 20; ++aaIdx) {
        const unsigned char aa = static_cast<unsigned char>(std::toupper(static_cast<unsigned char>(subMat->num2aa[aaIdx])));
        switch (aa) {
            case 'K': case 'R': case 'E': case 'D': case 'Q': case 'N': outLut[aaIdx] = 0; break;
            case 'C': outLut[aaIdx] = 1; break;
            case 'G': outLut[aaIdx] = 2; break;
            case 'H': outLut[aaIdx] = 3; break;
            case 'I': case 'L': case 'V': outLut[aaIdx] = 4; break;
            case 'M': outLut[aaIdx] = 5; break;
            case 'F': outLut[aaIdx] = 6; break;
            case 'Y': outLut[aaIdx] = 7; break;
            case 'W': outLut[aaIdx] = 8; break;
            case 'P': outLut[aaIdx] = 9; break;
            case 'S': case 'T': case 'A': outLut[aaIdx] = 10; break;
            default: return false;
        }
    }
    return true;
}

static bool shouldUseSeededGpuSearch(size_t numQueries, size_t targetDataBytes) {
    const char *envOverride = std::getenv("MMSEQS_GPU_SEEDED");
    if (envOverride != nullptr) {
        if (envOverride[0] == '0') {
            return false;
        }
        if (envOverride[0] == '1') {
            return true;
        }
    }
    if (numQueries < 64 || targetDataBytes == 0) {
        return false;
    }
    return targetDataBytes >= (256ull << 20) || targetDataBytes >= ((64ull << 30) / numQueries);
}

static int computeExactSelfUngappedScore(const unsigned char *querySeq, const int8_t *queryBias,
                                         int queryLen, const int8_t subMat21x21[441]) {
    int currentScore = 0;
    int bestScore = 0;
    for (int pos = 0; pos < queryLen; ++pos) {
        const int aa = (querySeq[pos] < 20u) ? static_cast<int>(querySeq[pos]) : 20;
        const int subScore = static_cast<int>(subMat21x21[aa * 21 + aa])
                           + (queryBias != nullptr ? static_cast<int>(queryBias[pos]) : 0);
        currentScore += subScore;
        if (currentScore < 0) {
            currentScore = 0;
        } else if (currentScore > bestScore) {
            bestScore = currentScore;
        }
    }
    return bestScore;
}

static bool passesTaxonomyFilter(QueryMatcherTaxonomyHook *taxonomyHook, DBKeyType targetKey) {
    if (taxonomyHook == nullptr) {
        return true;
    }
    const TaxID currTax = taxonomyHook->taxonomyMapping->lookup(targetKey);
    return taxonomyHook->expression[0]->isAncestor(currTax);
}

static void writeGpuPrefilterResults(Parameters &par, DBReader<DBKeyType> *tdbr, bool sameDB,
                                     DBWriter &resultWriter, EvalueComputation *evaluer,
                                     QueryMatcherTaxonomyHook *taxonomyHook,
                                     DBKeyType queryKey, int queryLen,
                                     const Marv::Result *results, size_t resultCount,
                                     bool forceSelfHit, int selfHitScore,
                                     std::vector<hit_t> &shortResults,
                                     std::vector<Matcher::result_t> &resultsAln,
                                     std::string &resultBuffer, char *lineBuffer) {
    bool sawSelfHit = false;
    for (size_t i = 0; i < resultCount; ++i) {
        const DBKeyType targetKey = tdbr->getDbKey(results[i].id);
        const int score = results[i].score;
        if (!passesTaxonomyFilter(taxonomyHook, targetKey)) {
            continue;
        }
        const bool hasDiagScore = (score > par.minDiagScoreThr);
        const bool isIdentity = (queryKey == targetKey && (par.includeIdentity || sameDB));
        if (isIdentity) {
            sawSelfHit = true;
        }
        if (isIdentity || hasDiagScore) {
            if (par.prefMode == Parameters::PREF_MODE_UNGAPPED_AND_GAPPED) {
                Matcher::result_t alignmentResult;
                alignmentResult.dbKey = targetKey;
                alignmentResult.eval = evaluer->computeEvalue(score, queryLen);
                alignmentResult.dbEndPos = results[i].dbEndPos;
                alignmentResult.dbLen = tdbr->getSeqLen(results[i].id);
                alignmentResult.qEndPos = results[i].qEndPos;
                alignmentResult.qLen = queryLen;
                const unsigned int queryAlnLen = static_cast<unsigned int>(std::max(alignmentResult.qEndPos, 1));
                const unsigned int targetAlnLen = static_cast<unsigned int>(std::max(alignmentResult.dbEndPos, 1));
                alignmentResult.seqId = Matcher::estimateSeqIdByScorePerCol(score, queryAlnLen, targetAlnLen);
                alignmentResult.qcov = (alignmentResult.qEndPos >= 0 && alignmentResult.qLen > 0)
                    ? SmithWaterman::computeCov(0, static_cast<unsigned int>(alignmentResult.qEndPos), alignmentResult.qLen)
                    : 0.0f;
                alignmentResult.dbcov = (alignmentResult.dbEndPos >= 0 && alignmentResult.dbLen > 0)
                    ? SmithWaterman::computeCov(0, static_cast<unsigned int>(alignmentResult.dbEndPos), alignmentResult.dbLen)
                    : 0.0f;
                alignmentResult.score = evaluer->computeBitScore(score);
                if (Alignment::checkCriteria(alignmentResult, isIdentity, par.evalThr, par.seqIdThr, par.alnLenThr, par.covMode, par.covThr)) {
                    resultsAln.emplace_back(alignmentResult);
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

    if (forceSelfHit && !sawSelfHit && par.prefMode != Parameters::PREF_MODE_UNGAPPED_AND_GAPPED) {
        const size_t selfTargetId = tdbr->getId(queryKey);
        if (selfTargetId != DB_ENTRY_NOT_FOUND && passesTaxonomyFilter(taxonomyHook, queryKey)) {
            hit_t hit;
            hit.seqId = queryKey;
            hit.prefScore = selfHitScore;
            hit.diagonal = 0;
            shortResults.emplace_back(hit);
        }
    }

    if (par.prefMode == Parameters::PREF_MODE_UNGAPPED_AND_GAPPED) {
        std::sort(resultsAln.begin(), resultsAln.end(), Matcher::compareHits);
        const size_t maxSeqs = std::min(par.maxResListLen, resultsAln.size());
        for (size_t i = 0; i < maxSeqs; ++i) {
            const size_t len = Matcher::resultToBuffer(lineBuffer, resultsAln[i], false);
            resultBuffer.append(lineBuffer, len);
        }
    } else {
        std::sort(shortResults.begin(), shortResults.end(), hit_t::compareHitsByScoreAndId);
        const size_t maxSeqs = std::min(par.maxResListLen, shortResults.size());
        for (size_t i = 0; i < maxSeqs; ++i) {
            const size_t len = QueryMatcher::prefilterHitToBuffer(lineBuffer, shortResults[i]);
            resultBuffer.append(lineBuffer, len);
        }
    }

    resultWriter.writeData(resultBuffer.c_str(), resultBuffer.length(), queryKey, 0);
    resultBuffer.clear();
    shortResults.clear();
    resultsAln.clear();
}

static void runSeededFilterOnGpu(Parameters &par, BaseMatrix *subMat, const int8_t *tinySubMat,
                                 DBReader<DBKeyType> *qdbr, DBReader<DBKeyType> *tdbr,
                                 const size_t *offsetData, const int32_t *lengthData,
                                 bool sameDB, bool gapped, size_t topN,
                                 const uint8_t aaToReduced11Lut[20],
                                 DBWriter &resultWriter, EvalueComputation *evaluer,
                                 QueryMatcherTaxonomyHook *taxonomyHook,
                                 Debug::Progress &progress) {
    int8_t subMat21x21[441];
    for (int targetAA = 0; targetAA < 21; ++targetAA) {
        for (int queryAA = 0; queryAA < 21; ++queryAA) {
            const short rawVal = subMat->subMatrix[targetAA][queryAA];
            subMat21x21[targetAA * 21 + queryAA] = static_cast<int8_t>(std::max<short>(-128, std::min<short>(127, rawVal)));
        }
    }

    Marv::SeededSearchConfig seededConfig;
    seededConfig.minScore = par.minDiagScoreThr;
    seededConfig.topN = static_cast<int>(topN);
    seededConfig.xDrop = 28;
    seededConfig.maxBucketCap = 4096;
    memcpy(seededConfig.aaToReduced11, aaToReduced11Lut, 20);

    const size_t numQueriesTotal = qdbr->getSize();
    const size_t numTargets = tdbr->getSize();
    const char *targetData = tdbr->getDataForFile(0);
    const size_t targetDataBytes = tdbr->getDataSizeForFile(0);
    const int querySeqType = qdbr->getDbtype();
    const bool keepIdentity = (par.includeIdentity || sameDB);

    Debug(Debug::INFO) << "Using multi-GPU spaced-seed ungapped prefilter (" << numQueriesTotal
                       << " queries vs " << numTargets << " targets)\n";

    std::vector<hit_t> shortResults;
    std::vector<Matcher::result_t> resultsAln;
    std::string resultBuffer;
    resultBuffer.reserve(262144);
    char lineBuffer[1024 + 32768];

    // Process queries in large host super-chunks (up to 2M queries / 600M residues) to keep host RAM bounded.
    const size_t maxSuperChunkQueries = 2000000ull;
    const size_t maxSuperChunkChars = 600000000ull;
    const int workerThreads = std::max(1, par.threads);

    // Flat bounded streaming buffers + reusable per-thread SIMD Smith-Waterman workspaces for gapped rescoring.
    struct GappedRescoreWorker {
        Sequence localQuerySeq;
        SmithWaterman aligner;
        std::vector<unsigned char> clampedTargetSeq;
        std::string emptyBacktrace;

        GappedRescoreWorker(size_t initialCapacity, BaseMatrix *matrix, bool compBias, float compBiasScale)
            : localQuerySeq(initialCapacity, Parameters::DBTYPE_AMINO_ACIDS, matrix, 0, false, compBias),
              aligner(initialCapacity, matrix->alphabetSize, compBias, compBiasScale, nullptr) {
            clampedTargetSeq.reserve(initialCapacity);
        }
    };

    const size_t maxCandidatesPerQuery = gapped ? (topN + (keepIdentity ? 1 : 0)) : 0;
    const size_t rescoreBytesPerQuery = std::max<size_t>(
        1ull, maxCandidatesPerQuery * (sizeof(uint32_t) + sizeof(Marv::Result))
    );
    const size_t rescoreMiniBatchQueries = gapped
        ? std::max<size_t>(1ull, std::min<size_t>(16384ull, (64ull << 20) / rescoreBytesPerQuery))
        : 0;
    const size_t rescoreFlatStride = std::max<size_t>(1ull, maxCandidatesPerQuery);
    std::vector<uint32_t> pendingCandidateIds;
    std::vector<size_t> pendingCandidateCounts;
    std::vector<size_t> pendingLocalQueryIndices;
    std::vector<Marv::Result> miniBatchResults;
    std::vector<size_t> miniBatchResultCounts;
    std::vector<std::unique_ptr<GappedRescoreWorker>> rescoreWorkers;
    if (gapped) {
        pendingCandidateIds.assign(rescoreMiniBatchQueries * rescoreFlatStride, 0);
        pendingCandidateCounts.assign(rescoreMiniBatchQueries, 0);
        pendingLocalQueryIndices.assign(rescoreMiniBatchQueries, 0);
        miniBatchResults.assign(rescoreMiniBatchQueries * rescoreFlatStride, Marv::Result(0, 0, -1, -1));
        miniBatchResultCounts.assign(rescoreMiniBatchQueries, 0);
        rescoreWorkers.resize(static_cast<size_t>(workerThreads));
    }
    const uint8_t gapOpenPenalty = static_cast<uint8_t>(
        std::max(0, std::min(255, par.gapOpen.values.aminoacid()))
    );
    const uint8_t gapExtendPenalty = static_cast<uint8_t>(
        std::max(0, std::min(255, par.gapExtend.values.aminoacid()))
    );

    std::vector<unsigned char> packedQuerySeqs;
    std::vector<int8_t> packedQueryBiases;
    std::vector<size_t> querySlotOffsets;
    std::vector<size_t> querySlotCapacities;
    std::vector<const unsigned char *> querySeqPtrs;
    std::vector<const int8_t *> queryBiasPtrs;
    std::vector<int> queryLengths;
    std::vector<DBKeyType> queryKeys;

    size_t superChunkBegin = 0;
    while (superChunkBegin < numQueriesTotal) {
        size_t superChunkEnd = superChunkBegin;
        size_t totalSlotBytes = 0;
        size_t maxQueryLenInSuperChunk = 0;
        while (superChunkEnd < numQueriesTotal && (superChunkEnd - superChunkBegin) < maxSuperChunkQueries) {
            // Allocate full raw sequence length because Sequence::mapSequence grows dynamically and never truncates to maxSeqLen.
            const size_t slotLen = static_cast<size_t>(qdbr->getSeqLen(superChunkEnd));
            if (superChunkEnd > superChunkBegin && totalSlotBytes + slotLen > maxSuperChunkChars) {
                break;
            }
            totalSlotBytes += slotLen;
            maxQueryLenInSuperChunk = std::max(maxQueryLenInSuperChunk, slotLen);
            ++superChunkEnd;
        }

        const size_t superChunkQueryCount = superChunkEnd - superChunkBegin;
        querySlotOffsets.resize(superChunkQueryCount);
        querySlotCapacities.resize(superChunkQueryCount);
        queryKeys.resize(superChunkQueryCount);
        queryLengths.resize(superChunkQueryCount);
        querySeqPtrs.resize(superChunkQueryCount);
        if (par.compBiasCorrection) {
            queryBiasPtrs.resize(superChunkQueryCount);
        }

        size_t runningOffset = 0;
        for (size_t i = 0; i < superChunkQueryCount; ++i) {
            const size_t queryIdx = superChunkBegin + i;
            const size_t slotLen = static_cast<size_t>(qdbr->getSeqLen(queryIdx));
            querySlotOffsets[i] = runningOffset;
            querySlotCapacities[i] = slotLen;
            queryKeys[i] = qdbr->getDbKey(queryIdx);
            runningOffset += slotLen;
        }

        packedQuerySeqs.resize(std::max<size_t>(1, totalSlotBytes));
        if (par.compBiasCorrection) {
            packedQueryBiases.resize(std::max<size_t>(1, totalSlotBytes));
        }

#ifdef OPENMP
#pragma omp parallel num_threads(workerThreads)
#endif
        {
            unsigned int threadIdx = 0;
#ifdef OPENMP
            threadIdx = static_cast<unsigned int>(omp_get_thread_num());
#endif
            Sequence localSeq(par.maxSeqLen, querySeqType, subMat, 0, false, par.compBiasCorrection);
            std::vector<float> localCompBias;
            if (par.compBiasCorrection) {
                localCompBias.resize(static_cast<size_t>(par.maxSeqLen) + 1, 0.0f);
            }

#ifdef OPENMP
#pragma omp for schedule(dynamic, 256)
#endif
            for (int64_t i = 0; i < static_cast<int64_t>(superChunkQueryCount); ++i) {
                const size_t localIdx = static_cast<size_t>(i);
                const size_t queryIdx = superChunkBegin + localIdx;
                const DBKeyType queryKey = queryKeys[localIdx];
                char *queryData = qdbr->getData(queryIdx, threadIdx);
                const unsigned int rawQueryLen = qdbr->getSeqLen(queryIdx);
                localSeq.mapSequence(queryIdx, queryKey, queryData, rawQueryLen);

                const size_t slotCapacity = querySlotCapacities[localIdx];
                const int mappedLen = static_cast<int>(
                    std::min<size_t>(static_cast<size_t>(std::max(0, localSeq.L)), slotCapacity)
                );
                const size_t offset = querySlotOffsets[localIdx];
                queryLengths[localIdx] = mappedLen;
                querySeqPtrs[localIdx] = packedQuerySeqs.data() + offset;

                if (mappedLen > 0) {
                    memcpy(packedQuerySeqs.data() + offset, localSeq.numSequence, static_cast<size_t>(mappedLen));
                    if (par.compBiasCorrection) {
                        if (static_cast<size_t>(mappedLen) >= localCompBias.size()) {
                            localCompBias.resize(static_cast<size_t>(mappedLen) + 1, 0.0f);
                        }
                        SubstitutionMatrix::calcLocalAaBiasCorrection(
                            subMat, localSeq.numSequence, mappedLen, localCompBias.data(), par.compBiasCorrectionScale
                        );
                        int8_t *dstBias = packedQueryBiases.data() + offset;
                        for (int pos = 0; pos < mappedLen; ++pos) {
                            const float rawBias = localCompBias[pos];
                            const short rounded = static_cast<short>((rawBias < 0.0f) ? (rawBias - 0.5f) : (rawBias + 0.5f));
                            dstBias[pos] = static_cast<int8_t>(std::max<short>(-128, std::min<short>(127, rounded)));
                        }
                        queryBiasPtrs[localIdx] = dstBias;
                    }
                } else if (par.compBiasCorrection) {
                    queryBiasPtrs[localIdx] = packedQueryBiases.data() + offset;
                }
            }
        }

        if (!gapped) {
            Marv::search_seeded_ungapped(
                targetData, offsetData, lengthData, numTargets, targetDataBytes,
                superChunkQueryCount,
                querySeqPtrs.data(),
                par.compBiasCorrection ? queryBiasPtrs.data() : nullptr,
                queryLengths.data(),
                subMat21x21,
                seededConfig,
                [&](size_t localQueryIdx, const Marv::Result *results, size_t count) {
                    const DBKeyType queryKey = queryKeys[localQueryIdx];
                    const int queryLen = queryLengths[localQueryIdx];
                    int selfScore = 0;
                    if (keepIdentity) {
                        selfScore = computeExactSelfUngappedScore(
                            querySeqPtrs[localQueryIdx],
                            par.compBiasCorrection ? queryBiasPtrs[localQueryIdx] : nullptr,
                            queryLen,
                            subMat21x21
                        );
                    }
                    writeGpuPrefilterResults(
                        par, tdbr, sameDB, resultWriter, evaluer, taxonomyHook,
                        queryKey, queryLen, results, count, keepIdentity, selfScore,
                        shortResults, resultsAln, resultBuffer, lineBuffer
                    );
                    progress.updateProgress();
                }
            );
        } else {
            // Stream seeded top-N candidates into bounded flat mini-batches (<= 64 MiB), rescore in parallel via SIMD Smith-Waterman,
            // and emit in deterministic ascending query order without per-query heap allocations.
            const size_t initialSwCapacity = std::min<size_t>(
                static_cast<size_t>(par.maxSeqLen),
                std::max<size_t>(256ull, maxQueryLenInSuperChunk)
            );
            size_t pendingBatchSize = 0;

            auto flushRescoreMiniBatch = [&]() {
                if (pendingBatchSize == 0) {
                    return;
                }

#ifdef OPENMP
#pragma omp parallel num_threads(workerThreads)
#endif
                {
                    size_t threadIdx = 0;
#ifdef OPENMP
                    threadIdx = static_cast<size_t>(omp_get_thread_num());
#endif
                    if (!rescoreWorkers[threadIdx]) {
                        rescoreWorkers[threadIdx].reset(
                            new GappedRescoreWorker(initialSwCapacity, subMat, par.compBiasCorrection, par.compBiasCorrectionScale)
                        );
                    }
                    GappedRescoreWorker &worker = *rescoreWorkers[threadIdx];

#ifdef OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
                    for (int64_t slot = 0; slot < static_cast<int64_t>(pendingBatchSize); ++slot) {
                        const size_t slotIdx = static_cast<size_t>(slot);
                        const size_t localQueryIdx = pendingLocalQueryIndices[slotIdx];
                        const size_t candidateCount = pendingCandidateCounts[slotIdx];
                        const int queryLen = queryLengths[localQueryIdx];
                        if (candidateCount == 0 || queryLen <= 0 || maxCandidatesPerQuery == 0) {
                            miniBatchResultCounts[slotIdx] = 0;
                            continue;
                        }

                        worker.localQuerySeq.mapSequence(
                            superChunkBegin + localQueryIdx,
                            queryKeys[localQueryIdx],
                            std::make_pair(querySeqPtrs[localQueryIdx], static_cast<unsigned int>(queryLen))
                        );
                        worker.aligner.ssw_init(&worker.localQuerySeq, tinySubMat, subMat);

                        const uint32_t *candidateIds = pendingCandidateIds.data() + slotIdx * rescoreFlatStride;
                        Marv::Result *outBegin = miniBatchResults.data() + slotIdx * rescoreFlatStride;
                        size_t outCount = 0;

                        for (size_t candidateIdx = 0; candidateIdx < candidateCount; ++candidateIdx) {
                            const uint32_t targetId = candidateIds[candidateIdx];
                            const size_t targetOffset = offsetData[targetId];
                            const size_t rawTargetLen = static_cast<size_t>(std::max<int32_t>(0, lengthData[targetId]));
                            const size_t maxAvailable = (targetOffset < targetDataBytes) ? (targetDataBytes - targetOffset) : 0;
                            const int targetLen = static_cast<int>(std::min(rawTargetLen, maxAvailable));
                            if (targetLen <= 0) {
                                outBegin[outCount++] = Marv::Result(targetId, 0, -1, -1);
                                continue;
                            }

                            worker.clampedTargetSeq.resize(static_cast<size_t>(targetLen));
                            const unsigned char *rawTargetPtr = reinterpret_cast<const unsigned char *>(targetData + targetOffset);
                            for (int pos = 0; pos < targetLen; ++pos) {
                                const unsigned char aa = rawTargetPtr[pos];
                                worker.clampedTargetSeq[static_cast<size_t>(pos)] = (aa < 20u) ? aa : static_cast<unsigned char>(20u);
                            }

                            const s_align res = worker.aligner.ssw_align(
                                worker.clampedTargetSeq.data(),
                                targetLen,
                                worker.emptyBacktrace,
                                gapOpenPenalty,
                                gapExtendPenalty,
                                Matcher::SCORE_ONLY,
                                par.evalThr,
                                evaluer,
                                par.covMode,
                                par.covThr,
                                par.correlationScoreWeight,
                                queryLen / 2
                            );
                            const int qEndPos = (res.dbEndPos1 >= 0) ? res.qEndPos1 : -1;
                            outBegin[outCount++] = Marv::Result(
                                targetId, static_cast<int>(res.score1), qEndPos, res.dbEndPos1
                            );
                        }
                        miniBatchResultCounts[slotIdx] = outCount;
                    }
                }

                for (size_t slotIdx = 0; slotIdx < pendingBatchSize; ++slotIdx) {
                    const size_t localQueryIdx = pendingLocalQueryIndices[slotIdx];
                    const Marv::Result *resultsPtr = miniBatchResults.data() + slotIdx * rescoreFlatStride;
                    // Candidates were already taxonomy-filtered during collection; skip redundant lookups here.
                    writeGpuPrefilterResults(
                        par, tdbr, sameDB, resultWriter, evaluer, nullptr,
                        queryKeys[localQueryIdx], queryLengths[localQueryIdx],
                        resultsPtr, miniBatchResultCounts[slotIdx],
                        false, 0,
                        shortResults, resultsAln, resultBuffer, lineBuffer
                    );
                    progress.updateProgress();
                }
                pendingBatchSize = 0;
            };

            Marv::search_seeded_ungapped(
                targetData, offsetData, lengthData, numTargets, targetDataBytes,
                superChunkQueryCount,
                querySeqPtrs.data(),
                par.compBiasCorrection ? queryBiasPtrs.data() : nullptr,
                queryLengths.data(),
                subMat21x21,
                seededConfig,
                [&](size_t localQueryIdx, const Marv::Result *results, size_t count) {
                    const size_t slotIdx = pendingBatchSize;
                    pendingLocalQueryIndices[slotIdx] = localQueryIdx;
                    uint32_t *dstCandidateIds = pendingCandidateIds.data() + slotIdx * rescoreFlatStride;
                    size_t keptCandidates = 0;
                    bool hasSelf = false;
                    const DBKeyType queryKey = queryKeys[localQueryIdx];
                    for (size_t hitIdx = 0; hitIdx < count && keptCandidates < topN; ++hitIdx) {
                        const DBKeyType targetKey = tdbr->getDbKey(results[hitIdx].id);
                        if (!passesTaxonomyFilter(taxonomyHook, targetKey)) {
                            continue;
                        }
                        dstCandidateIds[keptCandidates++] = results[hitIdx].id;
                        if (keepIdentity && targetKey == queryKey) {
                            hasSelf = true;
                        }
                    }
                    if (keepIdentity && !hasSelf && keptCandidates < maxCandidatesPerQuery) {
                        const size_t selfTargetId = tdbr->getId(queryKey);
                        if (selfTargetId != DB_ENTRY_NOT_FOUND && passesTaxonomyFilter(taxonomyHook, queryKey)) {
                            dstCandidateIds[keptCandidates++] = static_cast<uint32_t>(selfTargetId);
                        }
                    }
                    pendingCandidateCounts[slotIdx] = keptCandidates;
                    ++pendingBatchSize;
                    if (pendingBatchSize == rescoreMiniBatchQueries) {
                        flushRescoreMiniBatch();
                    }
                }
            );
            flushRescoreMiniBatch();
        }

        superChunkBegin = superChunkEnd;
    }
}

void runFilterOnGpu(Parameters & par, BaseMatrix * subMat, BaseMatrix * subMatAux, const int8_t * tinySubMat,
                    DBReader<DBKeyType> * qdbr, DBReader<DBKeyType> * tdbr, DBReader<DBKeyType> * qAuxProfileDbr,
                    bool sameDB, DBWriter & resultWriter, EvalueComputation * evaluer,
                    QueryMatcherTaxonomyHook *taxonomyHook){
    Debug::Progress progress(qdbr->getSize());
    const int querySeqType = qdbr->getDbtype();
    Sequence qSeq(par.maxSeqLen, querySeqType, subMat, 0, false, par.compBiasCorrection);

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
    const bool serverMode = (par.gpuServer != 0);
    // Keep per-query result list bounded by target DB size for local batched searches.
    const size_t topN = haveAuxQuery ? std::min(tdbr->getSize(), (size_t) Sequence::AUX_RESCORE_TOP_N)
                                     : (serverMode ? par.maxResListLen : std::min(tdbr->getSize(), par.maxResListLen));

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

    size_t* offsetData = nullptr;
    int32_t* lengthData = nullptr;
    std::vector<size_t> offsets;
    std::vector<int32_t> lengths;
    GPUSharedMemory* layout = nullptr;
    if (hash.empty()) {
        offsets.reserve(tdbr->getSize() + 1);
        lengths.reserve(tdbr->getSize());
        for (size_t id = 0; id < tdbr->getSize(); id++) {
            offsets.emplace_back(tdbr->getIndex()[id].offset);
            const size_t entryLen = tdbr->getIndex()[id].length;
            lengths.emplace_back(entryLen >= 2 ? static_cast<int32_t>(entryLen - 2) : 0);
        }
        if (tdbr->getSize() > 0) {
            offsets.emplace_back(offsets.back() + static_cast<size_t>(lengths.back()));
        } else {
            offsets.emplace_back(0);
        }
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

    const bool isProfileQuery = Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_HMM_PROFILE);
    uint8_t aaToReduced11Lut[20];
    const bool useSeededGpu = !serverMode
        && !packedTarget
        && !isProfileQuery
        && tdbr->getSize() > 0
        && qdbr->getSize() > 0
        && Marv::supportsSeededSearch()
        && buildReduced11LutFromSubMat(subMat, aaToReduced11Lut)
        && shouldUseSeededGpuSearch(qdbr->getSize(), tdbr->getDataSizeForFile(0));

    if (useSeededGpu) {
        runSeededFilterOnGpu(
            par, subMat, tinySubMat, qdbr, tdbr, offsetData, lengthData,
            sameDB, gapped, topN, aaToReduced11Lut,
            resultWriter, evaluer, taxonomyHook, progress
        );
        return;
    }

    if (!serverMode && tdbr->getSize() == 0) {
        for (size_t id = 0; id < qdbr->getSize(); id++) {
            resultWriter.writeData("", 0, qdbr->getDbKey(id), 0);
            progress.updateProgress();
        }
        return;
    }

    Sequence *seqAux = (qAuxProfileDbr != NULL)
        ? new Sequence(par.maxSeqLen, Parameters::DBTYPE_HMM_PROFILE, subMatAux, 0, false, false, false)
        : NULL;
    const unsigned char xPrimary = subMat->aa2num[static_cast<int>('X')];
    const int maskThreshold = par.maskNrepeats + 1;
    // Batch queries in local GPU mode so large uncached DBs are streamed once per batch instead of once per query.
    const size_t batchMax = serverMode ? 1 : (packedTarget ? 32 : 64);
    std::vector<std::vector<char>> batchQuerySeq(batchMax);
    std::vector<std::vector<int8_t>> batchProfile(batchMax), batchProfileAux(batchMax);
    std::vector<const char*> batchQueryPtr;
    std::vector<int8_t*> batchPssm, batchPssmAux;
    std::vector<int> batchLen;
    std::vector<DBKeyType> batchKey;
    std::vector<Marv::Result> batchResults;
    std::vector<hit_t> shortResults;
    std::vector<Matcher::result_t> resultsAln;

    size_t profileBufferLength = par.maxSeqLen;
    int8_t* profile = NULL;
    if (isProfileQuery == false) {
        profile = (int8_t*)malloc(subMat->alphabetSize * profileBufferLength * sizeof(int8_t));
    }

    std::string resultBuffer;
    resultBuffer.reserve(262144);
    char buffer[1024+32768];

    size_t compBufferSize = (par.maxSeqLen + 1) * sizeof(float);
    float *compositionBias = NULL;
    if (par.compBiasCorrection == true) {
        compositionBias = (float*)malloc(compBufferSize);
        memset(compositionBias, 0, compBufferSize);
    }

    batchResults.assign(batchMax * topN, Marv::Result(0, 0, -1, -1));

    Marv* marv = NULL;
    if (serverMode == false) {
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
        if (serverMode == false) {
            const size_t slot = batchKey.size() - 1;
            batchProfile[slot].assign(profile, profile + (size_t)subMat->alphabetSize * qSeq.L);
            batchPssm.emplace_back(batchProfile[slot].data());
            if (packedTarget) {
                std::vector<int8_t> &profileAux = batchProfileAux[slot];
                if (haveAuxQuery && fillAuxTable(profileAux, auxStates, qSeq, queryKey, subMatAux, qAuxProfileDbr, seqAux, 0) == false) {
                    Debug(Debug::WARNING) << "No matching aux-channel profile for query " << queryKey
                                          << "; scoring its aux channel as 0\n";
                } else if (haveAuxQuery == false) {
                    profileAux.assign((size_t)auxStates * qSeq.L, 0);
                }
                batchPssmAux.emplace_back(profileAux.data());
            } else {
                batchQuerySeq[slot].assign(reinterpret_cast<const char *>(qSeq.numSequence),
                                           reinterpret_cast<const char *>(qSeq.numSequence) + qSeq.L);
                batchQueryPtr.emplace_back(batchQuerySeq[slot].data());
            }
        } else if (packedTarget) {
            std::vector<int8_t> &profileAux = batchProfileAux[0];
            if (haveAuxQuery && fillAuxTable(profileAux, auxStates, qSeq, queryKey, subMatAux, qAuxProfileDbr, seqAux, 0) == false) {
                Debug(Debug::WARNING) << "No matching aux-channel profile for query " << queryKey
                                      << "; scoring its aux channel as 0\n";
            } else if (haveAuxQuery == false) {
                profileAux.assign((size_t)auxStates * qSeq.L, 0);
            }
            batchPssmAux.emplace_back(profileAux.data());
        }
        if (batchKey.size() < batchMax && id + 1 < qdbr->getSize()) {
            continue;
        }
        std::vector<Marv::Stats> batchStats(batchKey.size());
        if (serverMode == false && packedTarget) {
            batchStats = marv->search_scoreOnly_foldseek(batchResults.data(), batchLen, batchPssm, batchPssmAux, (int)topN,
                                                         true, true, (char)xPrimary, maskThreshold);
        } else if (serverMode == false) {
            batchStats = marvSearchBatch(*marv, gapped, batchQueryPtr, batchLen, batchPssm, (int)topN, batchResults.data());
        } else {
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
            const Marv::Result *results = batchResults.data() + slot * topN;
            const Marv::Stats &stats = batchStats[slot];
            writeGpuPrefilterResults(
                par, tdbr, sameDB, resultWriter, evaluer, taxonomyHook,
                batchKey[slot], batchLen[slot], results, stats.results,
                false, 0, shortResults, resultsAln, resultBuffer, buffer
            );
            progress.updateProgress();
        }
        batchKey.clear();
        batchLen.clear();
        batchQueryPtr.clear();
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
        Sequence qSeq(par.maxSeqLen, querySeqType, subMat, 0, false, par.compBiasCorrection);
        Sequence tSeq(par.maxSeqLen, targetSeqType, subMat, 0, false, par.compBiasCorrection);
        Sequence *seqAux = (qAuxProfileDbr != NULL)
            ? new Sequence(par.maxSeqLen, Parameters::DBTYPE_HMM_PROFILE, subMatAux, 0, false, false, false)
            : NULL;
        std::vector<int8_t> auxTable;
        bool haveAuxTable = false;
        SmithWaterman aligner(par.maxSeqLen, subMat->alphabetSize,
                              par.compBiasCorrection, par.compBiasCorrectionScale, NULL);
        // The gapless scan has its own runtime-dispatched implementation; the striped
        // Smith-Waterman aligner above is only needed for alignmentMode != 0.
        UngappedAligner *ungappedAligner = NULL;
        if (alignmentMode == 0) {
            ungappedAligner = new UngappedAligner(par.maxSeqLen, subMat->alphabetSize,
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
                    // carry the diagonal through to the rescore (biased into unsigned short;
                    // it is only ever read back by the aux rescore below)
                    hit.diagonal = useAux ? (unsigned short)(short)bestPrimaryDiagonal : 0;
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
                    const int diagonal = (int)(short)shortResults[i].diagonal;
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
        runFilterOnGpu(par, subMat, subMatAux, tinySubMat, qdbr, tdbr, qAuxProfileDbr, sameDB,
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
