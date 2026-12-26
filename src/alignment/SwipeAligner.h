#ifndef SWIPE_ALIGNER_H
#define SWIPE_ALIGNER_H

#include "StripedSmithWaterman.h"
#include "simd.h"

#include <string>
#include <vector>

class BaseMatrix;
class Sequence;

// SWIPE: one query against one target per SIMD lane
class SwipeAligner {
public:
    // one per matrix and scale, shared by all aligners
    struct BiasTable {
        std::vector<int8_t> bias;
        std::vector<int> offsets;
        // column of the substitution matrix for every letter
        std::vector<int16_t> letterScores;
    };

    SwipeAligner(BaseMatrix *subMat, const BiasTable *biasTable, size_t maxSeqLen, bool aaBiasCorrection, int gapOpen, int gapExtend);
    ~SwipeAligner();

    void initQuery(const Sequence *query);

    static BiasTable createBiasTable(const BaseMatrix *subMat, float scale);
    static void computeQueryBias(BaseMatrix *subMat, const Sequence *q, bool aaBiasCorrection, const BiasTable &biasTable, std::vector<int8_t> &bias);

    void alignForward(size_t count, const unsigned char *const *targets, const int *targetLengths, s_align *alignments);

    void alignBanded(size_t count, const unsigned char *const *targets, const int *targetLengths, const int *diagonals,
                     s_align *alignments, std::string *backtraces, const int *columnEnds, const int *minScores);

    // narrowest band fits in the trace buffer
    static bool canTraceBack(int queryLength) {
        return static_cast<size_t>(queryLength + 1) * (2 * MIN_BAND_HALF_WIDTH + 1) <= MAX_TRACE_CELLS;
    }

private:
    static const int MIN_BAND_HALF_WIDTH = 16;
    static const size_t MAX_TRACE_CELLS = 1024 * 1024;

    struct TargetBand {
        size_t id;
        int offset;
        int width;
        int rowBegin;
        int rowEnd;
        int columnEnd;
    };
    struct CompareTargetBand;

    template <typename T>
    void alignFull(const std::vector<size_t> &ids, const unsigned char *const *targets, const int *targetLengths, s_align *alignments);

    template <typename T>
    void fillRing(const TargetBand *bands, size_t bandCount, const unsigned char *const *targets, int ringSize, int m);

    template <typename T>
    void alignBand(const TargetBand *bands, size_t bandCount, const unsigned char *const *targets, const int *targetLengths,
                   s_align *alignments, std::string *backtraces);

    BaseMatrix *subMat;
    const BiasTable *biasTable;
    int alphabetSize;
    bool aaBiasCorrection;
    int gapOpen;
    int gapExtend;

    int queryLength;
    std::vector<unsigned char> query;
    std::vector<int8_t> bias;

    int matrixBias;
    int byteBias;

    simd_int *scoreLo8;
    simd_int *scoreHi8;
    simd_int *scoreLo16;
    simd_int *scoreHi16;

    size_t capacity;
    simd_int *rowBias8;
    simd_int *rowBias16;
    simd_int *rowSub16;
    simd_int *rowIndex;
    simd_int *hColumn;
    simd_int *eColumn;
    simd_int *columnScores;
    simd_int *ring;
    size_t ringCapacity;
    simd_int *band;
    size_t bandCapacity;
    simd_int *trace;
    size_t traceCapacity;

    std::vector<size_t> targetIds;
    std::vector<TargetBand> targetBands;

    void resize(size_t length);
};

class SwipeExtender {
public:
    static const int LANES = VECSIZE_INT * 4;

    struct Backtrace {
        size_t offset;
        size_t length;
    };

    SwipeExtender(BaseMatrix *subMat, int gapOpen, int gapExtend, int floorDistance, size_t memoryLimit, int threads);
    ~SwipeExtender();

    size_t addQuery(const Sequence *query, const int16_t *queryBias);
    void clearQueries();

    void extendBanded(size_t count, const size_t *queryIds, const unsigned char *const *targets, const int *targetLengths, const int *seedQueryPositions,
                      const int *seedTargetPositions, bool backward, int xDrop, int bandHalfWidth, s_align *alignments, std::string &backtraceData,
                      Backtrace *backtraces);

    int getCellScore(size_t queryId, int queryPos, unsigned char targetLetter) const {
        size_t pos = queryOffsets[queryId] + queryPos;
        return scoreRows[queries[pos] * 32 + targetLetter] + biases[pos];
    }

private:
    struct SeedExtension {
        size_t id;
        size_t queryId;
        int seedRow;
        int seedColumn;
        int left;
        int right;
        bool isWordAlignment;
    };
    struct CompareSeedExtension;

    template <typename T>
    void extendBand(const SeedExtension *extensions, size_t extensionCount, bool backward, int xDrop, const unsigned char *const *targets, const int *targetLengths,
                    s_align *alignments, std::string &backtraceData, Backtrace *backtraces);
    template <typename T>
    void finishLane(const SeedExtension &extension, int l, T edgeLeft, T edgeRight, int bestRow, int bestColumn, int laneOffset, T laneBest, int laneFloor, size_t laneStart,
                    bool backward, const int *targetLengths, size_t traceSteps, int traceWidth, s_align *alignments, std::string &backtraceData, Backtrace *backtraces);

    int gapOpen;
    int gapExtend;
    // X-drop below the lane best
    int floorDistance;
    int matrixBias;
    size_t memoryLimit;
    size_t threadMemory;

    // forward then reversed
    std::vector<unsigned char> queries;
    std::vector<int8_t> biases;
    std::vector<size_t> queryOffsets;
    std::vector<int> queryLengths;

    int8_t *scoreRows;
    // letters 16-31 need the second half of a score row
    bool hasHighLetters;

    simd_int *band;
    size_t bandCapacity;
    simd_int *trace;
    size_t traceCapacity;
    // computed words of every trace row
    std::vector<int> traceBegins;
    std::vector<int> traceEnds;
    std::vector<std::vector<unsigned char>> laneTargets;
    std::vector<unsigned char> zeroLetters;
    // saved trace words stored as bytes
    std::vector<std::vector<unsigned char>> laneTraces;
    // word w of spilled row r is at laneTraceStarts[r] + w
    std::vector<std::vector<ptrdiff_t>> laneTraceStarts;

    std::vector<SeedExtension> seedExtensions;
    std::vector<SeedExtension> nextExtensions;
};

#endif
