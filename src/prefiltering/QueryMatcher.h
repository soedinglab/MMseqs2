//
// Created by mad on 5/26/15.
//

#ifndef MMSEQS_QUERYTEMPLATEMATCHEREXACTMATCH_H
#define MMSEQS_QUERYTEMPLATEMATCHEREXACTMATCH_H

#include <cstdlib>
#include "itoa.h"
#include "EvalueComputation.h"
#include "FastHighBitMatcher.h"
#include "UngappedAlignment.h"
#include "KmerGenerator.h"


struct statistics_t{
    double kmersPerPos;
    size_t dbMatches;
    size_t doubleMatches;
    size_t querySeqLen;
    size_t diagonalOverflow;
    size_t resultsPassedPrefPerSeq;
    statistics_t() : kmersPerPos(0.0) , dbMatches(0) , doubleMatches(0), querySeqLen(0), diagonalOverflow(0), resultsPassedPrefPerSeq(0) {};
    statistics_t(double kmersPerPos, size_t dbMatches,
                 size_t doubleMatches, size_t querySeqLen, size_t diagonalOverflow, size_t resultsPassedPrefPerSeq) : kmersPerPos(kmersPerPos),
                                                                                                                      dbMatches(dbMatches),
                                                                                                                      doubleMatches(doubleMatches),
                                                                                                                      querySeqLen(querySeqLen),
                                                                                                                      diagonalOverflow(diagonalOverflow),
                                                                                                                      resultsPassedPrefPerSeq(resultsPassedPrefPerSeq){};
};

struct hit_t {
    DBKeyType seqId;
    int prefScore;
    unsigned short diagonal;

    static bool compareHitsByScoreAndId(const hit_t &first, const hit_t &second){
        if (abs(first.prefScore) > abs(second.prefScore))
            return true;
        if (abs(second.prefScore) > abs(first.prefScore))
            return false;
        if (first.seqId < second.seqId)
            return true;
        if (second.seqId < first.seqId)
            return false;
        return false;
    }
};

class QueryMatcherHook;

class QueryMatcher {
public:
    QueryMatcher(IndexTable *indexTable, SequenceLookup *sequenceLookup,
                 BaseMatrix *kmerSubMat, BaseMatrix *ungappedAlignmentSubMat,
                 short kmerThr, int kmerSize, size_t dbSize, unsigned int maxSeqLen,
                 size_t maxHitsPerQuery, bool aaBiasCorrection, float aaBiasCorrectionScale, bool diagonalScoringMode,
                 unsigned int minDiagScoreThr, bool takeOnlyBestKmer, bool isNucleotide,
                 BaseMatrix *ungappedAlignmentSubMatAux = NULL,
                 int targetSeqType = 0);
    ~QueryMatcher();

    // returns result for the sequence
    // identityId is the id of the identical sequence in the target database if there is any, DB_LOCAL_ID_INVALID otherwise
    std::pair<hit_t*, size_t> matchQuery(Sequence *querySeq, DBLocalId identityId, bool isNucleotide,
                                         Sequence *querySeqAux = NULL);

    void setQueryMatcherHook(QueryMatcherHook* hook) {
        this->hook = hook;
    }

    // set substituion matrix for KmerGenerator
    void setProfileMatrix(ScoreMatrix **matrix){
        kmerGenerator->setDivideStrategy(matrix);
    }

    // set substitution matrix
    void setSubstitutionMatrix(ScoreMatrix *three, ScoreMatrix *two) {
        kmerGenerator->setDivideStrategy(three, two);
    }

    // get statistics
    const statistics_t *getStatistics() {
        return stats;
    }

    static hit_t parsePrefilterHit(char* data) {
        hit_t result;
        const char *wordCnt[255];
        size_t cols = Util::getWordsOfLine(data, wordCnt, 254);
        if (cols == 3) {
            result.seqId = Util::fast_atoi<DBKeyType>(wordCnt[0]);
            result.prefScore = Util::fast_atoi<int>(wordCnt[1]);
            result.diagonal = static_cast<unsigned short>(Util::fast_atoi<short>(wordCnt[2]));
        } else {
            Debug(Debug::INFO) << "Invalid prefilter input: cols = " << cols << " wordCnt[0]: " << wordCnt[0] << "\n" ;
            EXIT(EXIT_FAILURE);
        }
        return result;
    }

    static std::vector<hit_t> parsePrefilterHits(char *data) {
        std::vector<hit_t> ret;
        while (*data != '\0') {
            hit_t result = parsePrefilterHit(data);
            ret.push_back(result);
            data = Util::skipLine(data);
        }
        return ret;
    }

    static void parsePrefilterHits(char *data, std::vector<hit_t> &entries) {
        while (*data != '\0') {
            hit_t result = parsePrefilterHit(data);
            entries.push_back(result);
            data = Util::skipLine(data);
        }
    }

    static size_t prefilterHitToBuffer(char *buff1, hit_t &h) {
        char * basePos = buff1;
        char * tmpBuff = Itoa::u64toa_sse2(static_cast<uint64_t>(h.seqId), buff1);
        *(tmpBuff-1) = '\t';
        int score = static_cast<int>(h.prefScore);
        tmpBuff = Itoa::i32toa_sse2(score, tmpBuff);
        *(tmpBuff-1) = '\t';
        int32_t diagonal = static_cast<short>(h.diagonal);
        tmpBuff = Itoa::i32toa_sse2(diagonal, tmpBuff);
        *(tmpBuff-1) = '\n';
        *(tmpBuff) = '\0';
        return tmpBuff - basePos;
    }

protected:
    const static int KMER_SCORE = 0;
    const static int UNGAPPED_DIAGONAL_SCORE = 1;

    // keeps stats for run
    statistics_t *stats;
    // scoring matrix for local amino acid bias correction
    BaseMatrix *kmerSubMat;
    // scoring matrix for ungapped alignment
    BaseMatrix *ungappedAlignmentSubMat;
    /* generates kmer lists */
    KmerGenerator *kmerGenerator;
    /* contains the sequences for a kmer */
    IndexTable *indexTable;
    // k of the k-mer
    int kmerSize;
    // local amino acid bias correction
    bool aaBiasCorrection;
    float scaleBiasCorr;
    // take only best kmer
    bool takeOnlyBestKmer;
    // kmer threshold for kmer generator
    short kmerThr;

    size_t dbSize;

    // matcher for diagonal
    UngappedAlignment *ungappedAlignment;
    UngappedAlignment *ungappedAlignmentAux;
    // ungappedAlignmentAux holds a profile of the current query
    bool queryHasAux;

    // score distribution of current query
    unsigned int *scoreSizes;

    // result hit buffer
    hit_t *resList;

    // evaluated bins (grows on demand; streamed/collapsed on bin boundaries in --diag-score 1)
    CounterResult *foundDiagonals;
    size_t foundDiagonalsSize;
    size_t peakFoundDiagonals;

    // max seq. per query
    size_t maxHitsPerQuery;

    float *compositionBias;

    // diagonal scoring active
    bool diagonalScoring;
    unsigned int minDiagScoreThr;

    Indexer idx;

    bool isNucleotide;

    const static size_t SCORE_RANGE = 256;

    QueryMatcherHook* hook;

    void updateScoreBins(CounterResult *result, size_t elementCount);
    unsigned int scoreSingleSequenceCombined(CounterResult &result);
    size_t dedupBinOrderedMaxScore(CounterResult *chunk, size_t chunkLen);
    static size_t flushScoredRange(void *ctx, size_t startIdx, size_t endIdx);

    static unsigned int computeScoreThreshold(const unsigned int *scoreSizes, size_t maxHitsPerQuery,
                                              unsigned int minThr, size_t &aboveCnt) {
        size_t foundHits = 0;
        unsigned int scoreThr = minThr;
        for (size_t s = SCORE_RANGE; s-- > minThr; ) {
            foundHits += scoreSizes[s];
            if (foundHits >= maxHitsPerQuery) {
                scoreThr = static_cast<unsigned int>(s);
                break;
            }
        }
        aboveCnt = foundHits;
        return scoreThr;
    }

    // match sequence against the IndexTable
    size_t match(Sequence *seq, float *compositionBias);

    // extract result from foundDiagonals
    template <int TYPE>
    std::pair<hit_t *, size_t> getResult(CounterResult * results,
                                         size_t resultSize,
                                         const DBLocalId id,
                                         const unsigned short thr,
                                         UngappedAlignment *ungappedAlignment,
                                         const int rescale);
    // compute double hits
    size_t getDoubleDiagonalMatches();

    size_t radixSortByScoreSize(const unsigned int *scoreSizes,
                                CounterResult *writePos, const unsigned int scoreThreshold,
                                const CounterResult *results, const size_t resultSize);

    CounterResult *filterAndSortByScore(CounterResult *src, size_t n, unsigned int thr,
                                        size_t aboveCnt, CounterResult *spare, size_t spareCap,
                                        size_t &outCount);

    std::pair<size_t, unsigned int> rescoreHits(Sequence * querySeq, Sequence * querySeqAux, unsigned int *scoreSizes, CounterResult *results,
                                                size_t resultSize, UngappedAlignment *align, int lowerBoundScore);

    FastHighBitMatcher *diagonalMatcher;
    std::vector<uint32_t> localSlot;
    std::vector<unsigned int> localFullScore;

    friend class QueryMatcherTaxonomyHook;
};

class QueryMatcherHook {
public:
    virtual ~QueryMatcherHook() {};
    // Implementations must preserve non-decreasing bin order (id >> binShift) of foundDiagonals entries.
    virtual size_t afterDiagonalMatchingHook(QueryMatcher& matcher, size_t resultSize) = 0;
};

#endif //MMSEQS_QUERYTEMPLATEMATCHEREXACTMATCH_H
