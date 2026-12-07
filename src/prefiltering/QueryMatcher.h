//
// Created by mad on 5/26/15.
//

#ifndef MMSEQS_QUERYTEMPLATEMATCHEREXACTMATCH_H
#define MMSEQS_QUERYTEMPLATEMATCHEREXACTMATCH_H

#include <cstdlib>
#include "itoa.h"
#include "EvalueComputation.h"
#include "CacheFriendlyOperations.h"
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

    size_t maxDbMatches;
    size_t dbSize;

    // result hit buffer
    //CacheFriendlyOperations * diagonalMatcher;
    unsigned int activeCounter;

    // matcher for diagonal
    UngappedAlignment *ungappedAlignment;
    UngappedAlignment *ungappedAlignmentAux;
    // ungappedAlignmentAux holds a profile of the current query
    bool queryHasAux;

    // score distribution of current query
    unsigned int *scoreSizes;

    // result hit buffer
    hit_t *resList;

    // i position to hits pointer
    IndexEntryLocal **indexPointer;

    // keeps data in inner loop
    IndexEntryLocal *__restrict databaseHits;

    // evaluated bins
    CounterResult *foundDiagonals;

    // size of max diagonalMatcher result objects
    size_t foundDiagonalsSize;

    // last data pointer (for overflow check)
    IndexEntryLocal *lastSequenceHit;

    // max seq. per query
    size_t maxHitsPerQuery;

    float *compositionBias;
    unsigned int *scoreBackup;

    // diagonal scoring active
    bool diagonalScoring;
    unsigned int minDiagScoreThr;

    Indexer idx;

    bool isNucleotide;

    const static size_t SCORE_RANGE = 256;

    QueryMatcherHook* hook;

    void updateScoreBins(CounterResult *result, size_t elementCount);
    unsigned int scoreSingleSequenceCombined(CounterResult &result);

    static unsigned int computeScoreThreshold(unsigned int * scoreSizes, size_t maxHitsPerQuery) {
        size_t foundHits = 0;
        size_t scoreThr = 0;
        for (scoreThr = SCORE_RANGE - 1; scoreThr > 0 ; scoreThr--) {
            foundHits += scoreSizes[scoreThr];
            if (foundHits >= maxHitsPerQuery) {
                break;
            }
        }
        return scoreThr;
    }

    // match sequence against the IndexTable
    size_t match(Sequence *seq, float *compositionBias);

    // extract result from databaseHits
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

    std::pair<size_t, unsigned int> rescoreHits(Sequence * querySeq, Sequence * querySeqAux, unsigned int *scoreSizes, CounterResult *results,
                                                size_t resultSize, UngappedAlignment *align, int lowerBoundScore);

#define CacheFriendlyOperations(x)  CacheFriendlyOperations<x> * cachedOperation##x
    CacheFriendlyOperations(2);
    CacheFriendlyOperations(4);
    CacheFriendlyOperations(8);
    CacheFriendlyOperations(16);
    CacheFriendlyOperations(32);
    CacheFriendlyOperations(64);
    CacheFriendlyOperations(128);
    CacheFriendlyOperations(256);
    CacheFriendlyOperations(512);
    CacheFriendlyOperations(1024);
    CacheFriendlyOperations(2048);
#undef CacheFriendlyOperations

    void initDiagonalMatcher(size_t dbsize, size_t maxDbMatches);

    void deleteDiagonalMatcher(unsigned int activeCounter);

    // find duplicates in the diagonal bins
    size_t findDuplicates(IndexEntryLocal **hitsByIndex, CounterResult *output,
                          size_t outputSize, unsigned short indexFrom, unsigned short indexTo);

    size_t findDuplicatesAndMergeScores(IndexEntryLocal **hitsByIndex, CounterResult *output, size_t outputSize,
                                        size_t prevCount, unsigned short indexFrom, unsigned short indexTo);

    size_t mergeElements(CounterResult *foundDiagonals, size_t hitCounter, bool keepHitsWithCounts = false);

    size_t keepMaxScoreElementOnly(CounterResult *foundDiagonals, size_t resultSize);

    friend class QueryMatcherTaxonomyHook;
};

class QueryMatcherHook {
public:
    virtual ~QueryMatcherHook() {};
    virtual size_t afterDiagonalMatchingHook(QueryMatcher& matcher, size_t resultSize) = 0;
};

#endif //MMSEQS_QUERYTEMPLATEMATCHEREXACTMATCH_H
