#include "simd.h"
#include "SubstitutionMatrix.h"
#include "QueryMatcher.h"
#include "FastSort.h"
#include "Util.h"

static const size_t INITIAL_FOUND_DIAGONALS_SIZE = 262144u;

QueryMatcher::QueryMatcher(IndexTable *indexTable, SequenceLookup *sequenceLookup,
                           BaseMatrix *kmerSubMat, BaseMatrix *ungappedAlignmentSubMat,
                           short kmerThr, int kmerSize, size_t dbSize,
                           unsigned int maxSeqLen, size_t maxHitsPerQuery, bool aaBiasCorrection, float aaBiasCorrectionScale,
                           bool diagonalScoring, unsigned int minDiagScoreThr, bool takeOnlyBestKmer, bool isNucleotide,
                           BaseMatrix *ungappedAlignmentSubMatAux,
                           int targetSeqType)
        : peakFoundDiagonals(0), idx(indexTable->getAlphabetSize(), kmerSize), isNucleotide(isNucleotide), hook(NULL)
{
    this->kmerSubMat = kmerSubMat;
    this->ungappedAlignmentSubMat = ungappedAlignmentSubMat;
    this->indexTable = indexTable;
    this->kmerSize = kmerSize;
    this->kmerThr = kmerThr;
    this->kmerGenerator = new KmerGenerator(kmerSize, indexTable->getAlphabetSize(), kmerThr);
    this->aaBiasCorrection = aaBiasCorrection;
    this->scaleBiasCorr = aaBiasCorrectionScale;
    this->takeOnlyBestKmer = takeOnlyBestKmer;
    this->stats = new statistics_t();
    this->dbSize = dbSize;
    this->foundDiagonalsSize = INITIAL_FOUND_DIAGONALS_SIZE;
    // we can never find more hits than dbSize
    this->maxHitsPerQuery = std::min(maxHitsPerQuery, dbSize);
    this->resList = (hit_t *) mem_align(ALIGN_INT, std::max<size_t>(1u, this->maxHitsPerQuery) * sizeof(hit_t));
    this->diagonalMatcher = new FastHighBitMatcher(dbSize, !diagonalScoring);
    this->foundDiagonals = (CounterResult *)malloc(foundDiagonalsSize * sizeof(CounterResult));
    Util::checkAllocation(foundDiagonals, "Can not allocate foundDiagonals memory in QueryMatcher");
    this->diagonalScoring = diagonalScoring;
    this->minDiagScoreThr = minDiagScoreThr;
    // data for histogram of score distribution
    this->scoreSizes = new unsigned int[SCORE_RANGE];
    memset(scoreSizes, 0, SCORE_RANGE * sizeof(unsigned int));
    // needed for p-value calc.
    ungappedAlignment = NULL;
    ungappedAlignmentAux = NULL;
    queryHasAux = false;
    if (diagonalScoring) {
        // Look up remap tables from the Sequence registry (registered by downstream projects e.g. Foldseek)
        const Sequence::SeqAuxInfo *auxInfo = Sequence::getAuxInfo(targetSeqType);
        const unsigned char *primaryRemap = (auxInfo != NULL) ? auxInfo->primaryRemap : NULL;
        const unsigned char *auxRemap = (auxInfo != NULL) ? auxInfo->auxRemap : NULL;
        // Both instances share the same sequenceLookup; each applies its own remap
        ungappedAlignment = new UngappedAlignment(maxSeqLen, ungappedAlignmentSubMat, sequenceLookup, primaryRemap);
        if (ungappedAlignmentSubMatAux != NULL && auxRemap != NULL) {
            ungappedAlignmentAux = new UngappedAlignment(maxSeqLen, ungappedAlignmentSubMatAux, sequenceLookup, auxRemap);
        }
        localSlot.assign(static_cast<size_t>(1u) << diagonalMatcher->getBinShift(), 0);
    }
    compositionBias = new float[maxSeqLen];
}

QueryMatcher::~QueryMatcher(){
    free(resList);
    delete[] scoreSizes;
    delete diagonalMatcher;
    free(foundDiagonals);
    delete[] compositionBias;
    if(ungappedAlignment != NULL){
        delete ungappedAlignment;
    }
    if (ungappedAlignmentAux != NULL) {
        delete ungappedAlignmentAux;
    }
    delete stats;
    delete kmerGenerator;
}

std::pair<hit_t*, size_t> QueryMatcher::matchQuery(Sequence *querySeq, DBLocalId identityId, bool isNucleotide, Sequence *querySeqAux) {
    querySeq->resetCurrPos();
//    std::cout << "Id: " << querySeq->getId() << std::endl;
    memset(scoreSizes, 0, SCORE_RANGE * sizeof(unsigned int));

    // bias correction
    if(aaBiasCorrection == true){
        if(Parameters::isEqualDbtype(querySeq->getSeqType(), Parameters::DBTYPE_AMINO_ACIDS)) {
            SubstitutionMatrix::calcLocalAaBiasCorrection(kmerSubMat, querySeq->numSequence, querySeq->L, compositionBias, scaleBiasCorr);
        }else{
            memset(compositionBias, 0, sizeof(float) * querySeq->L);
        }
    } else {
        memset(compositionBias, 0, sizeof(float) * querySeq->L);
    }
    queryHasAux = ungappedAlignmentAux != NULL && (querySeqAux != NULL || querySeq->numSequenceAux != NULL);
    this->isNucleotide = isNucleotide;
    if(diagonalScoring == true){
        ungappedAlignment->createProfile(querySeq, compositionBias);
        if (queryHasAux) {
            if (querySeqAux != NULL) {
                ungappedAlignmentAux->createProfile(querySeqAux, NULL, NULL);
            } else {
                ungappedAlignmentAux->createProfile(querySeq, NULL, querySeq->numSequenceAux);
            }
        }
    }
    peakFoundDiagonals = 0;
    size_t resultSize = match(querySeq, compositionBias);
    std::pair<hit_t *, size_t> queryResult;
    if (diagonalScoring) {
        size_t aboveCnt = 0;
        unsigned int diagonalThr = computeScoreThreshold(scoreSizes, this->maxHitsPerQuery, minDiagScoreThr, aboveCnt);
        unsigned int maxDiagonalScoreThr = (UCHAR_MAX - ungappedAlignment->getQueryBias());
        if (diagonalThr >= maxDiagonalScoreThr) {
            size_t filteredSize = 0;
            for (size_t i = 0; i < resultSize; ++i) {
                if (foundDiagonals[i].count >= diagonalThr) {
                    foundDiagonals[filteredSize++] = foundDiagonals[i];
                }
            }
            memset(scoreSizes, 0, SCORE_RANGE * sizeof(unsigned int));
            std::pair<size_t, unsigned int> rescoreResult = rescoreHits(
                    querySeq, querySeqAux, scoreSizes, foundDiagonals, filteredSize,
                    ungappedAlignment, maxDiagonalScoreThr);
            size_t newResultSize = rescoreResult.first;
            size_t sortedCount = 0;
            CounterResult *sorted = filterAndSortByScore(
                    foundDiagonals, newResultSize, 0, newResultSize,
                    foundDiagonals + newResultSize, foundDiagonalsSize - newResultSize, sortedCount);
            queryResult = getResult<UNGAPPED_DIAGONAL_SCORE>(
                    sorted, sortedCount, identityId, 0, ungappedAlignment, rescoreResult.second);
        } else {
            size_t sortedCount = 0;
            CounterResult *sorted = filterAndSortByScore(
                    foundDiagonals, resultSize, diagonalThr, aboveCnt,
                    foundDiagonals + resultSize, foundDiagonalsSize - resultSize, sortedCount);
            queryResult = getResult<UNGAPPED_DIAGONAL_SCORE>(
                    sorted, sortedCount, identityId, diagonalThr, ungappedAlignment, false);
        }
    } else {
        peakFoundDiagonals = resultSize;
        if (hook != NULL) {
            resultSize = hook->afterDiagonalMatchingHook(*this, resultSize);
        }
        updateScoreBins(foundDiagonals, resultSize);
        stats->doubleMatches = getDoubleDiagonalMatches();
        size_t aboveCnt = 0;
        unsigned int thr = computeScoreThreshold(scoreSizes, this->maxHitsPerQuery, minDiagScoreThr, aboveCnt);
        size_t sortedCount = 0;
        CounterResult *sorted = filterAndSortByScore(
                foundDiagonals, resultSize, thr, aboveCnt,
                foundDiagonals + resultSize, foundDiagonalsSize - resultSize, sortedCount);
        queryResult = getResult<KMER_SCORE>(sorted, sortedCount, identityId, thr, ungappedAlignment, false);
    }
    if(queryResult.second > 1){
        if (identityId != DB_LOCAL_ID_INVALID){
            SORT_SERIAL(resList + 1, resList + queryResult.second, hit_t::compareHitsByScoreAndId);
        } else{
            SORT_SERIAL(resList, resList + queryResult.second, hit_t::compareHitsByScoreAndId);
        }
    }
    if (foundDiagonalsSize > ((size_t)1 << 23) && peakFoundDiagonals <= INITIAL_FOUND_DIAGONALS_SIZE) {
        CounterResult *shrunk = (CounterResult *)malloc(INITIAL_FOUND_DIAGONALS_SIZE * sizeof(CounterResult));
        if (shrunk != NULL) {
            free(foundDiagonals);
            foundDiagonals = shrunk;
            foundDiagonalsSize = INITIAL_FOUND_DIAGONALS_SIZE;
        }
    }
    return queryResult;
}

size_t QueryMatcher::match(Sequence *seq, float *compositionBias) {
    enum { OFF_PF = 64, PREFETCH_LOCALITY = 2 };
    size_t kmerListLen = 0;
    size_t numMatches = 0;
    const size_t * __restrict offsets = indexTable->getOffsets();
    const IndexEntryLocal * __restrict baseEntries = indexTable->getEntries();
    FastHighBitMatcher *matcher = this->diagonalMatcher;
    while (seq->hasNextKmer()) {
        const unsigned char *kmer = seq->nextKmer();
        const unsigned char *pos = seq->getAAPosInSpacedPattern();
        const unsigned short current_i = seq->getCurrentPosition();

        float biasCorrection = 0;
        for (int i = 0; i < kmerSize; i++){
            biasCorrection += compositionBias[current_i + static_cast<short>(pos[i])];
        }
        if (seq->kmerContainsX()) {
            continue;
        }
        // round bias to next higher or lower value
        short bias = static_cast<short>((biasCorrection < 0.0) ? biasCorrection - 0.5: biasCorrection + 0.5);
        short kmerMatchScore = std::max(kmerThr - bias, 0);

        // adjust kmer threshold based on composition bias
        kmerGenerator->setThreshold(kmerMatchScore);

        const size_t *index;
        size_t exactKmer;
        size_t kmerElementSize;
        if (takeOnlyBestKmer) {
            kmerElementSize = 1;
            exactKmer = idx.int2index(kmer);
            index = &exactKmer;
        } else {
            std::pair<size_t*, size_t> kmerList = kmerGenerator->generateKmerList(kmer);
            kmerElementSize = kmerList.second;
            index = kmerList.first;
        }
        kmerListLen += kmerElementSize;

        const size_t primeOff = std::min<size_t>(kmerElementSize, OFF_PF);
        for (size_t p = 0; p < primeOff; ++p) {
            __builtin_prefetch(offsets + index[p], 0, PREFETCH_LOCALITY);
        }
        for (size_t kmerPos = 0; kmerPos < kmerElementSize; ++kmerPos) {
            if (LIKELY(kmerPos + OFF_PF < kmerElementSize)) {
                __builtin_prefetch(offsets + index[kmerPos + OFF_PF], 0, PREFETCH_LOCALITY);
            }
            const size_t k = index[kmerPos];
            const size_t off = offsets[k];
            const size_t len = offsets[k + 1] - off;
            if (len == 0) {
                continue;
            }
            numMatches += len;
            matcher->hashIndexEntry(current_i, baseEntries + off, len);
        }
    }
    const size_t hitCount = (numMatches > 0)
        ? matcher->findDuplicates(foundDiagonals, foundDiagonalsSize,
                                  std::max<size_t>(1000000u, dbSize),
                                  diagonalScoring ? &QueryMatcher::flushScoredRange : NULL, this)
        : 0;
    stats->diagonalOverflow = false;
    stats->doubleMatches = 0;
    stats->kmersPerPos = ((double)kmerListLen/(double)seq->L);
    stats->querySeqLen = seq->L;
    stats->dbMatches = numMatches;

    return hitCount;
}

size_t QueryMatcher::getDoubleDiagonalMatches(){
    size_t retValue = 0;
    for(size_t i = 1; i < SCORE_RANGE; i++){
        retValue += scoreSizes[i] * i;
        //std::cout << scoreSizes[i] * i << std::endl;
    }
    return retValue;
}

void QueryMatcher::updateScoreBins(CounterResult *result, size_t elementCount) {
    for(size_t i = 0; i < elementCount; i++){
        scoreSizes[result[i].count]++;
    }
}

size_t QueryMatcher::flushScoredRange(void *ctx, size_t startIdx, size_t endIdx) {
    QueryMatcher *self = (QueryMatcher *)ctx;
    if (endIdx > self->peakFoundDiagonals) {
        self->peakFoundDiagonals = endIdx;
    }
    size_t chunkLen = endIdx - startIdx;
    CounterResult *chunk = self->foundDiagonals + startIdx;
    if (self->hook != NULL) {
        // Rebase foundDiagonals onto the current bin span to preserve the public hook signature.
        CounterResult *saved = self->foundDiagonals;
        self->foundDiagonals = chunk;
        chunkLen = self->hook->afterDiagonalMatchingHook(*self, chunkLen);
        self->foundDiagonals = saved;
        if (chunkLen == 0) {
            return startIdx;
        }
    }
    self->ungappedAlignment->align(chunk, chunkLen);
    if (self->queryHasAux) {
        for (size_t i = 0; i < chunkLen; i++) {
            chunk[i].auxCount = chunk[i].count;
            chunk[i].count = 0;
        }
        self->ungappedAlignmentAux->align(chunk, chunkLen);
        for (size_t i = 0; i < chunkLen; i++) {
            unsigned int combined = (unsigned int)chunk[i].count + chunk[i].auxCount;
            chunk[i].count = (unsigned char)std::min(combined, 255u);
        }
    }
    return startIdx + self->dedupBinOrderedMaxScore(chunk, chunkLen);
}

static inline void flushScoreBin(
        const CounterResult * __restrict chunk, size_t start, size_t end,
        uint32_t * __restrict slot, uint32_t localMask, unsigned int * __restrict scoreSizes,
        unsigned int * __restrict fullScore, bool &hasSatCache) {
    if (UNLIKELY(hasSatCache)) {
        for (size_t k = start; k < end; ++k) {
            const uint32_t localId = chunk[k].id & localMask;
            slot[localId] = 0;
            fullScore[localId] = 0;
            scoreSizes[chunk[k].count]++;
        }
        hasSatCache = false;
        return;
    }
    for (size_t k = start; k < end; ++k) {
        slot[chunk[k].id & localMask] = 0;
        scoreSizes[chunk[k].count]++;
    }
}

size_t QueryMatcher::dedupBinOrderedMaxScore(CounterResult *chunk, size_t chunkLen) {
    uint32_t * __restrict slot = localSlot.data();
    unsigned int * __restrict fullScore = localFullScore.data();
    unsigned int * __restrict scores = scoreSizes;
    const unsigned int binShift = diagonalMatcher->getBinShift();
    const uint32_t localMask = ((uint32_t)1 << binShift) - 1u;
    const unsigned int satThr = UCHAR_MAX - ungappedAlignment->getQueryBias();
    const unsigned int minThr = minDiagScoreThr;
    size_t outIdx = 0;
    size_t binOutStart = 0;
    uint32_t curBin = UINT32_MAX;
    bool binHasSatCache = false;
    for (size_t i = 0; i < chunkLen; ++i) {
        CounterResult cur = chunk[i];
        if (cur.count < minThr) {
            continue;
        }
        const uint32_t bin = cur.id >> binShift;
        if (UNLIKELY(bin != curBin)) {
            flushScoreBin(chunk, binOutStart, outIdx, slot, localMask, scores, fullScore, binHasSatCache);
            binOutStart = outIdx;
            curBin = bin;
        }
        const uint32_t localId = cur.id & localMask;
        const uint32_t prevSlot = slot[localId];
        if (LIKELY(prevSlot == 0)) {
            slot[localId] = (uint32_t)((outIdx - binOutStart) + 1u);
            chunk[outIdx++] = cur;
        } else {
            CounterResult &best = chunk[binOutStart + (prevSlot - 1u)];
            bool better = (cur.count > best.count) || (cur.count == best.count && cur.diagonal < best.diagonal);
            if (UNLIKELY(best.count >= satThr && cur.count >= satThr)) {
                if (UNLIKELY(fullScore == NULL)) {
                    localFullScore.assign(localSlot.size(), 0);
                    fullScore = localFullScore.data();
                }
                const unsigned int cached = fullScore[localId];
                const unsigned int bestFull = (cached != 0) ? (cached - 1u) : scoreSingleSequenceCombined(best);
                const unsigned int curFull = scoreSingleSequenceCombined(cur);
                better = (curFull > bestFull) || (curFull == bestFull && better);
                fullScore[localId] = (better ? curFull : bestFull) + 1u;
                binHasSatCache = true;
            }
            if (better) {
                best = cur;
            }
        }
    }
    flushScoreBin(chunk, binOutStart, outIdx, slot, localMask, scores, fullScore, binHasSatCache);
    return outIdx;
}

unsigned int QueryMatcher::scoreSingleSequenceCombined(CounterResult &result) {
    unsigned int score = ungappedAlignment->scoreSingelSequenceByCounterResult(result);
    if (queryHasAux) {
        score += ungappedAlignmentAux->scoreSingelSequenceByCounterResult(result);
    }
    return score;
}

template <int TYPE>
std::pair<hit_t*, size_t> QueryMatcher::getResult(CounterResult * results,
                                                  size_t resultSize,
                                                  const DBLocalId id,
                                                  const unsigned short thr,
                                                  UngappedAlignment *align,
                                                  const int rescaleScore) {
    size_t currentHits = 0;
    if (id != DB_LOCAL_ID_INVALID) {
        hit_t *result = (resList + 0);
        unsigned short rawScore;
        if (TYPE == KMER_SCORE) {
            rawScore = UCHAR_MAX;
        } else {
            rawScore = USHRT_MAX;
        }
        result->seqId = id;
        result->prefScore = rawScore;
        result->diagonal = 0;
        //result->pScore = (((float)rawScore) - mu)/ sqrtMu;
        currentHits++;
    }

    for (size_t i = 0; i < resultSize && currentHits < maxHitsPerQuery; i++) {
        const DBLocalId seqIdCurr = results[i].id;
        const unsigned int scoreCurr = results[i].count;
        const int diagCurr = static_cast<short>(results[i].diagonal);

        bool aboveThreshold = scoreCurr >= thr;
        bool isNotQueryId = (id != seqIdCurr);
        // write result to list
        //std::cout << i << "\t" << results[i].id << "\t" << (int)results[i].count << "\t" << results[i].diagonal << std::endl;
        if (aboveThreshold && isNotQueryId) {
            hit_t *result = (resList + currentHits);
            result->seqId = seqIdCurr;
            result->prefScore = scoreCurr;
            result->diagonal = diagCurr;
            //printf("%d\t%d\t%f\t%f\t%f\t%f\t%f\n", result->seqId, scoreCurr, seqLens[seqIdCurr], mu, logMatchProb, logScoreFactorial[scoreCurr]);
            if (TYPE == KMER_SCORE) {
                // make sure score is not great > 255
                result->prefScore = scoreCurr;
            } else {
                //need to get the real score
                if (rescaleScore != 0) {
                    unsigned int newScore = (UCHAR_MAX - align->getQueryBias());
                    newScore += (scoreCurr * rescaleScore / 255);
                    result->prefScore = newScore;
                } else if (static_cast<int>(scoreCurr) >= (UCHAR_MAX - align->getQueryBias())) {
                    unsigned int newScore = scoreSingleSequenceCombined(results[i]);
                    result->prefScore = newScore;
                }
            }
            currentHits++;
        }
    }

    return std::make_pair(resList, currentHits);
}

size_t QueryMatcher::radixSortByScoreSize(const unsigned int * scoreSizes,
                                          CounterResult *writePos,
                                          const unsigned int scoreThreshold,
                                          const CounterResult *results,
                                          const size_t resultSize) {
    if (scoreThreshold >= SCORE_RANGE || resultSize == 0) {
        return 0;
    }
    CounterResult * ptr[SCORE_RANGE];
    CounterResult * p = writePos;
    for (size_t i = SCORE_RANGE; i-- > scoreThreshold; ) {
        ptr[i] = p;
        p += scoreSizes[i];
    }
    for (size_t i = 0; i < resultSize; i++) {
        const unsigned int scoreCurr = results[i].count;
        if (scoreCurr >= scoreThreshold) {
            *ptr[scoreCurr]++ = results[i];
        }
    }
    return static_cast<size_t>(p - writePos);
}

CounterResult *QueryMatcher::filterAndSortByScore(CounterResult *src, size_t n, unsigned int thr,
                                                  size_t aboveCnt, CounterResult *spare, size_t spareCap,
                                                  size_t &outCount) {
    if (aboveCnt <= spareCap) {
        outCount = radixSortByScoreSize(scoreSizes, spare, thr, src, n);
        return spare;
    }
    size_t kept = n;
    if (thr > 0) {
        kept = 0;
        for (size_t i = 0; i < n; ++i) {
            src[kept] = src[i];
            kept += (src[i].count >= thr);
        }
    }
    SORT_SERIAL(src, src + kept, CounterResult::sortScore);
    outCount = kept;
    return src;
}

std::pair<size_t, unsigned int> QueryMatcher::rescoreHits(Sequence * querySeq, Sequence * querySeqAux, unsigned int * scoreSizes, CounterResult *results,
                                                          size_t resultSize, UngappedAlignment *align, int lowerBoundScore) {
    size_t elements = 0;
    const unsigned char * query = querySeq->numSequence;
    int maxSelfScore = align->scoreSingleSequence(std::make_pair(query, querySeq->L), 0,0);
    if (ungappedAlignmentAux != NULL) {
        if (querySeqAux != NULL) {
            maxSelfScore += ungappedAlignmentAux->scoreSingleSequence(
                    std::make_pair(querySeqAux->numSequence, (unsigned int)querySeqAux->L), 0, 0);
        } else if (querySeq->numSequenceAux != NULL) {
            const unsigned char *queryAux = querySeq->numSequenceAux;
            maxSelfScore += ungappedAlignmentAux->scoreSingleSequence(std::make_pair(queryAux, querySeq->L), 0, 0);
        }
    }

    maxSelfScore = (maxSelfScore-lowerBoundScore);
    maxSelfScore = std::max(1, maxSelfScore);
    maxSelfScore = std::min(maxSelfScore, USHRT_MAX);
    float fltMaxSelfScore = static_cast<float>(maxSelfScore);
    for (size_t i = 0; i < resultSize && results[i].count >= lowerBoundScore; i++) {
        unsigned int newScore = scoreSingleSequenceCombined(results[i]);
        newScore -= lowerBoundScore;
        float score = static_cast<float>(std::min(newScore, static_cast<unsigned int>(USHRT_MAX)));
        results[i].count = static_cast<unsigned char>((score/fltMaxSelfScore) * static_cast<float>(UCHAR_MAX) + 0.5);
        scoreSizes[results[i].count] += 1;
        elements++;
    }
    return std::make_pair(elements, maxSelfScore);
}

template std::pair<hit_t *, size_t>  QueryMatcher::getResult<0>(CounterResult * results, size_t resultSize,
                                                                const DBLocalId id, const unsigned short thr,
                                                                UngappedAlignment * align, const int rescaleScore);
template std::pair<hit_t *, size_t>  QueryMatcher::getResult<1>(CounterResult * results, size_t resultSize,
                                                                const DBLocalId id, const unsigned short thr,
                                                                UngappedAlignment * align, const int rescaleScore);
