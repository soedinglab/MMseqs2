#ifndef SWIPE_ALIGNER_H
#define SWIPE_ALIGNER_H

#include "StripedSmithWaterman.h"

#include <cstddef>
#include <cstdint>
#include <vector>

class BaseMatrix;
class Sequence;

// SWIPE: one query (sequence or HMM profile) against one target per SIMD lane
class SwipeAligner {
public:
    static const int MAX_LETTERS = 32;

    SwipeAligner(BaseMatrix *subMat, bool aaBiasCorrection, float aaBiasCorrectionScale, int gapOpen, int gapExtend);
    ~SwipeAligner();

    static bool isSupported();
    static size_t minBatchSize();

    void initQuery(const Sequence *query);

    // Computes forward Smith-Waterman score and end position for `count` targets.
    // Hits with score < minScore may skip exact end-position recovery (always returned with score < minScore).
    // Sets alignments[i].word = 0 (8-bit), 1 (16-bit), or 2 (overflowed 16-bit -> caller falls back to SSW).
    void alignForward(size_t count, const unsigned char *const *targets, const int *targetLengths, s_align *alignments, int minScore = 0);

private:
    struct SimdData;

    template <typename T, bool UsePssm>
    void alignBlockMaxK2(const std::vector<size_t> &ids, const unsigned char *const *targets, const int *targetLengths, s_align *alignments, int minScore);

    BaseMatrix *subMat;
    int alphabetSize;
    bool aaBiasCorrection;
    float aaBiasCorrectionScale;
    int gapOpen;
    int gapExtend;

    bool isProfile;
    int startWord;
    int queryLength;
    int minSub;
    int maxSub;

    std::vector<int8_t> bias;
    std::vector<float> tmpBias;

    SimdData *simd;
    std::vector<size_t> targetIds;

    void resize(size_t length);
};

#endif
