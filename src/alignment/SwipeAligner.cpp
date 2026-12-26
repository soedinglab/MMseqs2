// the kernels are 128 or 256 bit wide, also in an AVX512 build
#define MMSEQS_FORCE_SIMD256 1

#include "SwipeAligner.h"
#include "SubstitutionMatrix.h"
#include "Sequence.h"
#include "Debug.h"
#include "Util.h"
#include "FastSort.h"

#include <algorithm>

template <typename T>
struct SwipeLanes;

template <>
struct SwipeLanes<uint8_t> {
    static const int COUNT = VECSIZE_INT * 4;
    static const int MAX = UINT8_MAX;
    static inline simd_int set(int x) { return simdi8_set(static_cast<char>(x)); }
    static inline simd_int addScore(simd_int a, simd_int b, simd_int bias) { return simdui8_subs(simdui8_adds(a, b), bias); }
    static inline simd_int adds(simd_int a, simd_int b) { return simdui8_adds(a, b); }
    static inline simd_int subs(simd_int a, simd_int b) { return simdui8_subs(a, b); }
    static inline simd_int max(simd_int a, simd_int b) { return simdui8_max(a, b); }
    static inline simd_int gt(simd_int a, simd_int b) { return simdi8_gt(simdi_xor(a, simdi8_set(-128)), simdi_xor(b, simdi8_set(-128))); }
    static inline simd_int eq(simd_int a, simd_int b) { return simdi8_eq(a, b); }
};

template <>
struct SwipeLanes<int16_t> {
    static const int COUNT = VECSIZE_INT * 2;
    static const int MAX = INT16_MAX;
    static inline simd_int set(int x) { return simdi16_set(static_cast<short>(x)); }
    static inline simd_int addScore(simd_int a, simd_int b, simd_int) { return simdi16_max(simdi16_adds(a, b), simdi_setzero()); }
    static inline simd_int subs(simd_int a, simd_int b) { return simdi16_subs(a, b); }
    static inline simd_int max(simd_int a, simd_int b) { return simdi16_max(a, b); }
    static inline simd_int gt(simd_int a, simd_int b) { return simdi16_gt(a, b); }
    static inline simd_int eq(simd_int a, simd_int b) { return simdi16_eq(a, b); }
    static inline simd_int adds(simd_int a, simd_int b) { return simdi16_add(a, b); }
};

static const int SWIPE_MAX_LANES = VECSIZE_INT * 4;

// shuffle indices into the 0-15 and 16-31 score tables
template <typename T>
static inline void getLaneIndices(const unsigned char *letters, simd_int &indexLo, simd_int &indexHi) {
    unsigned char lo[SWIPE_MAX_LANES];
    unsigned char hi[SWIPE_MAX_LANES];
    for (int l = 0; l < SwipeLanes<T>::COUNT; l++) {
        unsigned char c = letters[l];
        lo[l * sizeof(T)] = (c < 16) ? c : 0x80;
        hi[l * sizeof(T)] = (c >= 16) ? static_cast<unsigned char>(c - 16) : 0x80;
        if (sizeof(T) == 2) {
            lo[l * 2 + 1] = 0x80;
            hi[l * 2 + 1] = 0x80;
        }
    }
    indexLo = simdi_loadu((const simd_int *) lo);
    indexHi = simdi_loadu((const simd_int *) hi);
}

static inline simd_int computeLaneScores(simd_int scoreLo, simd_int scoreHi, simd_int indexLo, simd_int indexHi) {
    return simdi_or(simdi8_shuffle(scoreLo, indexLo), simdi8_shuffle(scoreHi, indexHi));
}

template <typename T>
static inline T getLaneValue(const simd_int *v, int lane) {
    return ((const T *) v)[lane];
}

template <typename T>
static inline void setLaneValue(simd_int *v, int lane, T value) {
    ((T *) v)[lane] = value;
}

// as SubstitutionMatrix::calcLocalAaBiasCorrection
static const int BIAS_WINDOW_SIZE = 40;

// float part of calcLocalAaBiasCorrection
__attribute__((noinline)) static int8_t computeLetterBias(const BaseMatrix *subMat, const short *subMatRow, int sumSubScores, int windowLength, float scale) {
    float deltaS_i = (float) sumSubScores;
    deltaS_i /= -1.0 * static_cast<float>(windowLength);
    for (int a = 0; a < subMat->alphabetSize; a++) {
        deltaS_i += subMat->pBack[a] * static_cast<float>(subMatRow[a]);
    }
    float compositionBias = scale * deltaS_i;
    return static_cast<int8_t>((compositionBias < 0.0) ? compositionBias - 0.5 : compositionBias + 0.5);
}

SwipeAligner::BiasTable SwipeAligner::createBiasTable(const BaseMatrix *subMat, float scale) {
    BiasTable biasTable;
    biasTable.offsets.resize((BIAS_WINDOW_SIZE + 1) * subMat->alphabetSize);
    biasTable.letterScores.resize(subMat->alphabetSize * MAX_LETTERS, 0);
    for (int a = 0; a < subMat->alphabetSize; a++) {
        for (int b = 0; b < subMat->alphabetSize; b++) {
            biasTable.letterScores[b * MAX_LETTERS + a] = subMat->subMatrix[a][b];
        }
    }
    for (int windowLength = 1; windowLength <= BIAS_WINDOW_SIZE; windowLength++) {
        const int otherLetters = windowLength - 1;
        for (int r = 0; r < subMat->alphabetSize; r++) {
            const short *subMatRow = subMat->subMatrix[r];
            int minScore = *std::min_element(subMatRow, subMatRow + subMat->alphabetSize);
            int maxScore = *std::max_element(subMatRow, subMatRow + subMat->alphabetSize);
            biasTable.offsets[windowLength * subMat->alphabetSize + r] = static_cast<int>(biasTable.bias.size()) - otherLetters * minScore;
            for (int sum = otherLetters * minScore; sum <= otherLetters * maxScore; sum++) {
                biasTable.bias.push_back(computeLetterBias(subMat, subMatRow, sum, windowLength, scale));
            }
        }
    }
    return biasTable;
}

void SwipeAligner::computeQueryBias(BaseMatrix *subMat, const Sequence *q, bool aaBiasCorrection, const BiasTable &biasTable, std::vector<int8_t> &bias) {
    bias.assign(q->L, 0);
    if (aaBiasCorrection) {
        const unsigned char *seq = q->numSequence;
        // score sum of the window for every letter
        int16_t windowScores[MAX_LETTERS] = {0};
        int minPos = 0;
        int maxPos = 0;
        for (int i = 0; i < q->L; i++) {
            for (; maxPos < std::min(q->L, i + BIAS_WINDOW_SIZE / 2); maxPos++) {
                const int16_t *letterScores = biasTable.letterScores.data() + seq[maxPos] * MAX_LETTERS;
                for (int a = 0; a < MAX_LETTERS; a++) {
                    windowScores[a] += letterScores[a];
                }
            }
            for (; minPos < std::max(0, i - BIAS_WINDOW_SIZE / 2); minPos++) {
                const int16_t *letterScores = biasTable.letterScores.data() + seq[minPos] * MAX_LETTERS;
                for (int a = 0; a < MAX_LETTERS; a++) {
                    windowScores[a] -= letterScores[a];
                }
            }
            int sumSubScores = windowScores[seq[i]] - subMat->subMatrix[seq[i]][seq[i]];
            int windowLength = maxPos - minPos;
            bias[i] = biasTable.bias[biasTable.offsets[windowLength * subMat->alphabetSize + seq[i]] + sumSubScores];
        }
    }
}

SwipeAligner::SwipeAligner(BaseMatrix *subMat, const BiasTable *biasTable, size_t maxSeqLen, bool aaBiasCorrection, int gapOpen, int gapExtend)
    : subMat(subMat), biasTable(biasTable), alphabetSize(subMat->alphabetSize), aaBiasCorrection(aaBiasCorrection),
      gapOpen(gapOpen), gapExtend(gapExtend), queryLength(0), matrixBias(0), byteBias(0), capacity(0), rowBias8(NULL), rowSub16(NULL), rowIndex(NULL),
      hColumn(NULL), eColumn(NULL) {
    if (alphabetSize > SwipeAligner::MAX_LETTERS) {
        Debug(Debug::ERROR) << "SWIPE supports alphabets of at most 32 letters\n";
        EXIT(EXIT_FAILURE);
    }
    bias.reserve(maxSeqLen);
    columnScores = malloc_simd_int(2 * alphabetSize * sizeof(simd_int));
    scoreLo8 = malloc_simd_int(alphabetSize * sizeof(simd_int));
    scoreHi8 = malloc_simd_int(alphabetSize * sizeof(simd_int));
    scoreLo16 = malloc_simd_int(alphabetSize * sizeof(simd_int));
    scoreHi16 = malloc_simd_int(alphabetSize * sizeof(simd_int));
    for (int a = 0; a < alphabetSize; a++) {
        for (int b = 0; b < alphabetSize; b++) {
            matrixBias = std::max(matrixBias, -static_cast<int>(subMat->subMatrix[a][b]));
        }
    }
    for (int a = 0; a < alphabetSize; a++) {
        unsigned char lo8[sizeof(simd_int)], hi8[sizeof(simd_int)], lo16[sizeof(simd_int)], hi16[sizeof(simd_int)];
        for (size_t p = 0; p < sizeof(simd_int); p++) {
            int bLo = p % 16;
            int bHi = 16 + p % 16;
            int sLo = (bLo < alphabetSize) ? subMat->subMatrix[bLo][a] : 0;
            int sHi = (bHi < alphabetSize) ? subMat->subMatrix[bHi][a] : 0;
            lo8[p] = static_cast<unsigned char>(sLo + matrixBias);
            hi8[p] = static_cast<unsigned char>(sHi + matrixBias);
            lo16[p] = static_cast<unsigned char>(sLo + 64);
            hi16[p] = static_cast<unsigned char>(sHi + 64);
        }
        scoreLo8[a] = simdi_loadu((const simd_int *) lo8);
        scoreHi8[a] = simdi_loadu((const simd_int *) hi8);
        scoreLo16[a] = simdi_loadu((const simd_int *) lo16);
        scoreHi16[a] = simdi_loadu((const simd_int *) hi16);
    }
}

SwipeAligner::~SwipeAligner() {
    free(scoreLo8);
    free(scoreHi8);
    free(scoreLo16);
    free(scoreHi16);
    free(rowBias8);
    free(rowSub16);
    free(rowIndex);
    free(hColumn);
    free(eColumn);
    free(columnScores);
}

void SwipeAligner::resize(size_t length) {
    if (length <= capacity) {
        return;
    }
    free(rowBias8);
    free(rowSub16);
    free(rowIndex);
    free(hColumn);
    free(eColumn);
    capacity = length;
    rowBias8 = malloc_simd_int(capacity * sizeof(simd_int));
    rowSub16 = malloc_simd_int(capacity * sizeof(simd_int));
    rowIndex = malloc_simd_int(capacity * sizeof(simd_int));
    hColumn = malloc_simd_int((capacity + 1) * sizeof(simd_int));
    eColumn = malloc_simd_int((capacity + 1) * sizeof(simd_int));
}

void SwipeAligner::initQuery(const Sequence *q) {
    queryLength = q->L;
    resize(static_cast<size_t>(queryLength) + 1);
    query.assign(q->numSequence, q->numSequence + queryLength);
    computeQueryBias(subMat, q, aaBiasCorrection, *biasTable, bias);
    int minBias = 0;
    for (int i = 0; i < queryLength; i++) {
        minBias = std::min(minBias, static_cast<int>(bias[i]));
    }
    byteBias = matrixBias - minBias;
    for (int i = 0; i < queryLength; i++) {
        rowBias8[i] = simdi8_set(static_cast<char>(bias[i] - minBias));
        rowSub16[i] = simdi16_set(static_cast<short>(64 - bias[i]));
    }
}

template <typename T>
static inline void setLaneResult(s_align &a, int best, int column, int row, int overflowScore) {
    a.score1 = best;
    a.dbEndPos1 = (best == 0) ? -1 : column;
    a.qEndPos1 = (best == 0) ? -1 : row;
    a.word = (best >= overflowScore) ? ((sizeof(T) == 1) ? 1 : 2) : ((sizeof(T) == 1) ? 0 : 1);
}

template <typename T>
void SwipeAligner::alignFull(const std::vector<size_t> &ids, const unsigned char *const *targets, const int *targetLengths, s_align *alignments) {
    typedef SwipeLanes<T> V;
    int lanes = V::COUNT;
    int qLen = queryLength;
    const unsigned char *rowLetters = query.data();
    const simd_int *rowBias = rowBias8;
    const simd_int *scoreLo = (sizeof(T) == 1) ? scoreLo8 : scoreLo16;
    const simd_int *scoreHi = (sizeof(T) == 1) ? scoreHi8 : scoreHi16;
    simd_int vZero = simdi_setzero();
    // 16 bit lanes subtract up to 192 from a saturated score
    int overflowScore = (sizeof(T) == 2) ? V::MAX - 255 : V::MAX - byteBias;
    for (int i = 0; i < qLen; i++) {
        hColumn[i] = vZero;
        eColumn[i] = vZero;
        rowIndex[i] = V::set(i);
    }

    long laneTargetId[SWIPE_MAX_LANES];
    int laneColumn[SWIPE_MAX_LANES];
    int laneColumns[SWIPE_MAX_LANES];
    int laneBest[SWIPE_MAX_LANES];
    int laneBestColumn[SWIPE_MAX_LANES];
    int laneBestRow[SWIPE_MAX_LANES];
    for (int l = 0; l < lanes; l++) {
        laneTargetId[l] = -1;
    }
    size_t next = 0;
    int active = 0;

    // 16 bit lanes take two columns per pass
    int columnCount = (sizeof(T) == 2) ? 2 : 1;
    const simd_int *rowSub = rowSub16;
    simd_int vGapO = V::set(gapOpen);
    simd_int vGapE = V::set(gapExtend);
    unsigned char letters[SWIPE_MAX_LANES];
    T colMax[2][SWIPE_MAX_LANES];
    T colPos[2][SWIPE_MAX_LANES];
    // row bits above 16 of long queries
    T colPosHigh[2][SWIPE_MAX_LANES];
    bool finished[SWIPE_MAX_LANES];
    while (true) {
        for (int l = 0; l < lanes; l++) {
            while (laneTargetId[l] < 0 && next < ids.size()) {
                size_t id = ids[next++];
                if (targetLengths[id] <= 0) {
                    setLaneResult<T>(alignments[id], 0, 0, qLen - 1, overflowScore);
                    continue;
                }
                laneTargetId[l] = static_cast<long>(id);
                laneColumn[l] = 0;
                laneColumns[l] = targetLengths[id];
                laneBest[l] = 0;
                laneBestColumn[l] = 0;
                laneBestRow[l] = qLen - 1;
                active++;
                for (int i = 0; i < qLen; i++) {
                    setLaneValue<T>(hColumn + i, l, 0);
                    setLaneValue<T>(eColumn + i, l, 0);
                }
            }
        }
        if (active == 0) {
            break;
        }

        for (int c = 0; c < columnCount; c++) {
            for (int l = 0; l < lanes; l++) {
                long id = laneTargetId[l];
                int column = laneColumn[l] + c;
                if (id < 0 || column >= laneColumns[l]) {
                    letters[l] = 0;
                } else {
                    letters[l] = targets[id][column];
                }
            }
            simd_int indexLo, indexHi;
            getLaneIndices<T>(letters, indexLo, indexHi);
            for (int a = 0; a < alphabetSize; a++) {
                columnScores[c * alphabetSize + a] = computeLaneScores(scoreLo[a], scoreHi[a], indexLo, indexHi);
            }
        }
        simd_int vColMax[2] = {vZero, vZero};
        simd_int vColPos[2] = {vZero, vZero};
        simd_int vColPosHigh[2] = {vZero, vZero};
        if (sizeof(T) == 2) {
            const simd_int *W1 = columnScores + alphabetSize;
            simd_int vHd0 = vZero;
            simd_int vHd1 = vZero;
            simd_int vF0 = vZero;
            simd_int vF1 = vZero;
            for (int i = 0; i < qLen; i++) {
                simd_int rs = rowSub[i];
                simd_int e = eColumn[i];
                simd_int hl = hColumn[i];
                // next F from H before F
                simd_int hBeforeF0 = simdi16_max(simdui16_subs(simdi16_adds(vHd0, columnScores[rowLetters[i]]), rs), e);
                simd_int h0 = simdi16_max(hBeforeF0, vF0);
                simd_int e1 = simdi16_max(simdui16_subs(e, vGapE), simdui16_subs(h0, vGapO));
                vF0 = simdi16_max(simdui16_subs(vF0, vGapE), simdui16_subs(hBeforeF0, vGapO));
                simd_int hBeforeF1 = simdi16_max(simdui16_subs(simdi16_adds(vHd1, W1[rowLetters[i]]), rs), e1);
                simd_int h1 = simdi16_max(hBeforeF1, vF1);
                eColumn[i] = simdi16_max(simdui16_subs(e1, vGapE), simdui16_subs(h1, vGapO));
                vF1 = simdi16_max(simdui16_subs(vF1, vGapE), simdui16_subs(hBeforeF1, vGapO));
                vHd0 = hl;
                vHd1 = h0;
                hColumn[i] = h1;
                simd_int gt0 = V::gt(h0, vColMax[0]);
                simd_int gt1 = V::gt(h1, vColMax[1]);
                vColPos[0] = simdi8_blend(vColPos[0], rowIndex[i], gt0);
                vColMax[0] = V::max(vColMax[0], h0);
                vColPos[1] = simdi8_blend(vColPos[1], rowIndex[i], gt1);
                vColMax[1] = V::max(vColMax[1], h1);
                if (qLen > 65536) {
                    simd_int high = V::set(i >> 16);
                    vColPosHigh[0] = simdi8_blend(vColPosHigh[0], high, gt0);
                    vColPosHigh[1] = simdi8_blend(vColPosHigh[1], high, gt1);
                }
            }
        } else {
            const simd_int *W = columnScores;
            simd_int vBias = V::set(byteBias);
            simd_int vHd = vZero;
            simd_int vF = vZero;
            for (int i = 0; i < qLen; i++) {
                simd_int s = V::adds(W[rowLetters[i]], rowBias[i]);
                simd_int e = eColumn[i];
                // next F from H before F
                simd_int hBeforeF = V::max(V::addScore(vHd, s, vBias), e);
                simd_int h = V::max(hBeforeF, vF);
                vHd = hColumn[i];
                hColumn[i] = h;
                simd_int colMax = V::max(vColMax[0], h);
                vColPos[0] = simdi8_blend(rowIndex[i], vColPos[0], V::eq(colMax, vColMax[0]));
                vColMax[0] = colMax;
                eColumn[i] = V::max(V::subs(e, vGapE), V::subs(h, vGapO));
                vF = V::max(V::subs(vF, vGapE), V::subs(hBeforeF, vGapO));
            }
        }
        for (int c = 0; c < columnCount; c++) {
            simdi_storeu((simd_int *) colMax[c], vColMax[c]);
            simdi_storeu((simd_int *) colPos[c], vColPos[c]);
            if (sizeof(T) == 2 && qLen > 65536) {
                simdi_storeu((simd_int *) colPosHigh[c], vColPosHigh[c]);
            }
        }
        // skip the second column after a target ends
        for (int l = 0; l < lanes; l++) {
            finished[l] = (laneTargetId[l] < 0);
        }
        for (int c = 0; c < columnCount; c++) {
            for (int l = 0; l < lanes; l++) {
                if (finished[l]) {
                    continue;
                }
                if (colMax[c][l] > laneBest[l]) {
                    laneBest[l] = colMax[c][l];
                    laneBestColumn[l] = laneColumn[l];
                    if (sizeof(T) == 2) {
                        laneBestRow[l] = static_cast<int>(static_cast<uint16_t>(colPos[c][l])
                            | (qLen > 65536 ? (static_cast<uint32_t>(static_cast<uint16_t>(colPosHigh[c][l])) << 16) : 0));
                    } else {
                        int row = static_cast<uint8_t>(colPos[c][l]);
                        while (row < qLen && getLaneValue<T>(hColumn + row, l) != colMax[c][l]) {
                            row += 256;
                        }
                        laneBestRow[l] = row;
                    }
                }
                laneColumn[l]++;
                if (laneColumn[l] == laneColumns[l] || laneBest[l] >= overflowScore) {
                    setLaneResult<T>(alignments[laneTargetId[l]], laneBest[l], laneBestColumn[l], laneBestRow[l], overflowScore);
                    laneTargetId[l] = -1;
                    active--;
                    finished[l] = true;
                }
            }
        }
    }
}

static void clearSwipeAlign(s_align &a) {
    a.qStartPos1 = -1;
    a.dbStartPos1 = -1;
    a.ref_end2 = -1;
    a.score2 = 0;
    a.cigar = NULL;
    a.cigarLen = 0;
    a.identicalAACnt = 0;
}

struct CompareTargetLength {
    const int *targetLengths;

    bool operator()(size_t a, size_t b) const {
        return (targetLengths[a] != targetLengths[b]) ? targetLengths[a] > targetLengths[b] : a < b;
    }
};

void SwipeAligner::alignForward(size_t count, const unsigned char *const *targets, const int *targetLengths, s_align *alignments) {
    for (size_t i = 0; i < count; i++) {
        alignments[i].score1 = 0;
        clearSwipeAlign(alignments[i]);
    }
    // 8 bit first, then 16 bit, longest targets first
    for (int word = 0; word < 2; word++) {
        targetIds.clear();
        for (size_t i = 0; i < count; i++) {
            if (alignments[i].word == word) {
                targetIds.push_back(i);
            }
        }
        if (targetIds.empty()) {
            continue;
        }
        CompareTargetLength compare = { targetLengths };
        SORT_SERIAL(targetIds.begin(), targetIds.end(), compare);
        if (word == 0) {
            alignFull<uint8_t>(targetIds, targets, targetLengths, alignments);
        } else {
            alignFull<int16_t>(targetIds, targets, targetLengths, alignments);
        }
    }
}
