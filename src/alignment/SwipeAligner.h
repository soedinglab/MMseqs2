#ifndef SWIPE_ALIGNER_H
#define SWIPE_ALIGNER_H

#include "StripedSmithWaterman.h"
#include "simd.h"

#include <vector>

class BaseMatrix;
class Sequence;

// SWIPE: one query against one target per SIMD lane
class SwipeAligner {
public:
    static const int MAX_LETTERS = 32;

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

private:
    template <typename T>
    void alignFull(const std::vector<size_t> &ids, const unsigned char *const *targets, const int *targetLengths, s_align *alignments);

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
    simd_int *rowSub16;
    simd_int *rowIndex;
    simd_int *hColumn;
    simd_int *eColumn;
    simd_int *columnScores;

    std::vector<size_t> targetIds;

    void resize(size_t length);
};

#endif
