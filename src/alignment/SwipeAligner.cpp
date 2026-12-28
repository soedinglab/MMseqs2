// the kernels are 128 or 256 bit wide, also in an AVX512 build
#define MMSEQS_FORCE_SIMD256 1

#include "simd.h"
#include "SwipeAligner.h"
#include "SubstitutionMatrix.h"
#include "Sequence.h"
#include "Parameters.h"
#include "Debug.h"
#include "FastSort.h"

#include <algorithm>
#include <cstring>
#include <limits>
#include <type_traits>

// ARM Clang >= 20.1.5 may define AVX2 (32B SIMDe vectors) alongside NEON; only use 16B NEON intrinsics when vector width is 16B
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE) && !defined(AVX2) && !defined(AVX512)
#define SWIPE_USE_NEON 1
#endif

static const int SWIPE_BLOCK_ROWS = 32;

struct alignas(ALIGN_INT) SwipeHePair {
    simd_int h;
    simd_int e;
};
static_assert(sizeof(SwipeHePair) == 2 * sizeof(simd_int), "SwipeHePair must be tightly packed");

struct SwipeAligner::SimdData {
    size_t capacity = 0;
    void *queryBuf = NULL;
    // interleaved [2*i] = lo (0..15), [2*i + 1] = hi (16..31), signed int8
    simd_int *pssm8 = NULL;
    SwipeHePair *heColumn = NULL;
    simd_int *hColPrev = NULL;
#ifndef SWIPE_USE_NEON
    void *matrixBuf = NULL;
    simd_int *scoreLo8 = NULL;
    simd_int *scoreHi8 = NULL;
    simd_int *columnScores = NULL;
    simd_int *rowBias8 = NULL;
    simd_int *rowBias16 = NULL;
    std::vector<unsigned char> query;
    bool hasRowBias8 = false;
    bool hasRowBias16 = false;
#endif

    ~SimdData() {
        free(queryBuf);
#ifndef SWIPE_USE_NEON
        free(matrixBuf);
#endif
    }
};

bool SwipeAligner::isSupported() {
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
    return false;
#elif defined(SIMDE_X86_SSE2_NATIVE) && !defined(SIMDE_X86_SSE4_1_NATIVE)
    // Plain SSE2 lacks native pshufb (SSSE3), pmaxsb and pblendvb (SSE4.1); SIMDe emulation is slower than Farrar
    return false;
#else
    return true;
#endif
}

size_t SwipeAligner::minBatchSize() {
    // Below one full 8-bit vector of targets, lane underutilization makes SWIPE slower than striped Farrar
    return sizeof(simd_int);
}

struct LaneIdx {
    simd_int lo;
#ifndef SWIPE_USE_NEON
    simd_int hi;
#endif
};

template <typename T>
struct SwipeOpsBase {
    typedef typename std::make_unsigned<T>::type BlkT;
    static const int LANES = static_cast<int>(sizeof(simd_int) / sizeof(T));
    static const int FLOOR = (sizeof(T) == 1) ? -128 : 0;
    static const int OVERFLOW_SCORE = std::numeric_limits<T>::max();
    static const int BLK_WRAP = 1 << (8 * sizeof(T));
    static const int WORD = static_cast<int>(sizeof(T) - 1);

#ifndef SWIPE_USE_NEON
    static inline LaneIdx getLaneIndices(const unsigned char *letters) {
        unsigned char lo[sizeof(simd_int)], hi[sizeof(simd_int)];
        memset(lo, 0x80, sizeof(lo));
        memset(hi, 0x80, sizeof(hi));
        // For int16_t, place index in the high byte of each 16-bit lane so srai(8) sign-extends cleanly
        for (int l = 0; l < LANES; l++) {
            const size_t pos = static_cast<size_t>(l) * sizeof(T) + (sizeof(T) - 1);
            const unsigned char c = letters[l];
            if (c < 16) {
                lo[pos] = c;
            } else {
                hi[pos] = static_cast<unsigned char>(c - 16);
            }
        }
        return { simdi_loadu(reinterpret_cast<const simd_int *>(lo)),
                 simdi_loadu(reinterpret_cast<const simd_int *>(hi)) };
    }

    static inline simd_int rawLookup(simd_int lo, simd_int hi, LaneIdx idx) {
        return simdi_or(simdi8_shuffle(lo, idx.lo), simdi8_shuffle(hi, idx.hi));
    }
#endif
};

template <typename T>
struct SwipeOps;

// Signed int8 shifted by -128 (floor = -128 -> true 0, saturates at +127 -> true 255)
template <>
struct SwipeOps<int8_t> : SwipeOpsBase<int8_t> {
    static inline simd_int set(int x) { return simdi8_set(static_cast<char>(x)); }
    static inline simd_int max(simd_int a, simd_int b) { return simdi8_max(a, b); }
    static inline simd_int gt(simd_int a, simd_int b) { return simdi8_gt(a, b); }
    static inline simd_int adds(simd_int a, simd_int b) { return simdi8_adds(a, b); }
    static inline simd_int gapSubs(simd_int a, simd_int b) { return simdi8_subs(a, b); }
    static inline simd_int addBias(simd_int s, simd_int rb) { return simdi8_adds(s, rb); }

#ifdef SWIPE_USE_NEON
    static inline LaneIdx getLaneIndices(const unsigned char *letters) {
        return { simdi_loadu(reinterpret_cast<const simd_int *>(letters)) };
    }

    static inline void lookupPssm2(const simd_int *pssmRow, LaneIdx i0, LaneIdx i1, simd_int &s0, simd_int &s1) {
        uint8x16x2_t tbl = vld1q_u8_x2(reinterpret_cast<const uint8_t *>(pssmRow));
        s0 = vreinterpretq_s64_u8(vqtbl2q_u8(tbl, vreinterpretq_u8_s64(i0.lo)));
        s1 = vreinterpretq_s64_u8(vqtbl2q_u8(tbl, vreinterpretq_u8_s64(i1.lo)));
    }
#else
    static inline simd_int lookupPair(simd_int lo, simd_int hi, LaneIdx idx) {
        return rawLookup(lo, hi, idx);
    }

    static inline void lookupPssm2(const simd_int *pssmRow, LaneIdx i0, LaneIdx i1, simd_int &s0, simd_int &s1) {
        const simd_int pLo = pssmRow[0], pHi = pssmRow[1];
        s0 = lookupPair(pLo, pHi, i0);
        s1 = lookupPair(pLo, pHi, i1);
    }
#endif
};

// Unshifted int16 (Nonnegative-e theorem: e >= 0 clamps max(adds(vHd, s), e) >= 0 automatically, range 0..32766)
// Reuses signed pssm8 / scoreLo8 / scoreHi8 directly via sign-extension
template <>
struct SwipeOps<int16_t> : SwipeOpsBase<int16_t> {
    static inline simd_int set(int x) { return simdi16_set(static_cast<short>(x)); }
    static inline simd_int max(simd_int a, simd_int b) { return simdi16_max(a, b); }
    static inline simd_int gt(simd_int a, simd_int b) { return simdi16_gt(a, b); }
    static inline simd_int adds(simd_int a, simd_int b) { return simdi16_adds(a, b); }
    static inline simd_int gapSubs(simd_int a, simd_int b) { return simdui16_subs(a, b); }
    static inline simd_int addBias(simd_int s, simd_int rb) { return simdi16_add(s, rb); }

#ifdef SWIPE_USE_NEON
    static inline LaneIdx getLaneIndices(const unsigned char *letters) {
        return { vreinterpretq_s64_u8(vcombine_u8(vld1_u8(letters), vdup_n_u8(0))) };
    }

    static inline void lookupPssm2(const simd_int *pssmRow, LaneIdx i0, LaneIdx i1, simd_int &s0, simd_int &s1) {
        int8x16x2_t tbl = vld1q_s8_x2(reinterpret_cast<const int8_t *>(pssmRow));
        s0 = vreinterpretq_s64_s16(vmovl_s8(vqtbl2_s8(tbl, vget_low_u8(vreinterpretq_u8_s64(i0.lo)))));
        s1 = vreinterpretq_s64_s16(vmovl_s8(vqtbl2_s8(tbl, vget_low_u8(vreinterpretq_u8_s64(i1.lo)))));
    }
#else
    static inline simd_int lookupPair(simd_int lo, simd_int hi, LaneIdx idx) {
        return simdi16_srai(rawLookup(lo, hi, idx), 8);
    }

    static inline void lookupPssm2(const simd_int *pssmRow, LaneIdx i0, LaneIdx i1, simd_int &s0, simd_int &s1) {
        const simd_int pLo = pssmRow[0], pHi = pssmRow[1];
        s0 = lookupPair(pLo, pHi, i0);
        s1 = lookupPair(pLo, pHi, i1);
    }
#endif
};

template <typename T>
static inline T getLaneValue(const simd_int *v, int lane) {
    T value;
    memcpy(&value, reinterpret_cast<const char *>(v) + static_cast<size_t>(lane) * sizeof(T), sizeof(T));
    return value;
}

static inline void packScoreTable(const int8_t scores[SwipeAligner::MAX_LETTERS], simd_int &lo, simd_int &hi) {
    int8_t lo8[sizeof(simd_int)], hi8[sizeof(simd_int)];
    for (size_t p = 0; p < sizeof(simd_int); p++) {
        lo8[p] = scores[p & 15];
        hi8[p] = scores[16 + (p & 15)];
    }
    lo = simdi_loadu(reinterpret_cast<const simd_int *>(lo8));
    hi = simdi_loadu(reinterpret_cast<const simd_int *>(hi8));
}

SwipeAligner::SwipeAligner(BaseMatrix *subMat, bool aaBiasCorrection, float aaBiasCorrectionScale, int gapOpen, int gapExtend)
    : subMat(subMat), alphabetSize(subMat->alphabetSize), aaBiasCorrection(aaBiasCorrection),
      aaBiasCorrectionScale(aaBiasCorrectionScale), gapOpen(gapOpen), gapExtend(gapExtend),
      isProfile(false), startWord(0), queryLength(0), minSub(0), maxSub(0), simd(new SimdData()) {
    if (alphabetSize > SwipeAligner::MAX_LETTERS) {
        Debug(Debug::ERROR) << "SWIPE supports alphabets of at most 32 letters\n";
        EXIT(EXIT_FAILURE);
    }
    for (int a = 0; a < alphabetSize; a++) {
        for (int b = 0; b < alphabetSize; b++) {
            int s = subMat->subMatrix[a][b];
            minSub = std::min(minSub, s);
            maxSub = std::max(maxSub, s);
        }
    }
#ifndef SWIPE_USE_NEON
    simd->matrixBuf = mem_align(ALIGN_INT, 4 * static_cast<size_t>(alphabetSize) * sizeof(simd_int));
    simd_int *matPtr = static_cast<simd_int *>(simd->matrixBuf);
    simd->scoreLo8 = matPtr;
    simd->scoreHi8 = matPtr + alphabetSize;
    simd->columnScores = matPtr + 2 * alphabetSize;
    for (int a = 0; a < alphabetSize; a++) {
        int8_t scores[MAX_LETTERS] = {0};
        for (int b = 0; b < alphabetSize; b++) {
            scores[b] = static_cast<int8_t>(subMat->subMatrix[b][a]);
        }
        packScoreTable(scores, simd->scoreLo8[a], simd->scoreHi8[a]);
    }
#endif
}

SwipeAligner::~SwipeAligner() {
    delete simd;
}

void SwipeAligner::resize(size_t length) {
    if (length <= simd->capacity) {
        return;
    }
    free(simd->queryBuf);
    const size_t cap = std::max(length, simd->capacity * 2);
    simd->capacity = cap;
#ifdef SWIPE_USE_NEON
    const size_t vecsPerRow = 5;
#else
    const size_t vecsPerRow = 7;
#endif
    simd->queryBuf = mem_align(ALIGN_INT, vecsPerRow * cap * sizeof(simd_int));
    simd_int *p = static_cast<simd_int *>(simd->queryBuf);
    simd->pssm8 = p;
    p += 2 * cap;
    simd->heColumn = reinterpret_cast<SwipeHePair *>(p);
    p += 2 * cap;
    simd->hColPrev = p;
#ifndef SWIPE_USE_NEON
    p += cap;
    simd->rowBias8 = p;
    p += cap;
    simd->rowBias16 = p;
#endif
}

void SwipeAligner::initQuery(const Sequence *q) {
    queryLength = q->L;
    isProfile = Parameters::isEqualDbtype(q->getSequenceType(), Parameters::DBTYPE_HMM_PROFILE);
    resize(static_cast<size_t>(queryLength));

    const bool gapsFitInt8 = (gapOpen <= 127 && gapExtend <= 127);
    if (isProfile) {
        startWord = gapsFitInt8 ? 0 : 1;
        const int8_t *mat = q->getAlignmentProfile();
        const int aaCount = static_cast<int>(Sequence::PROFILE_AA_SIZE);
        for (int i = 0; i < queryLength; i++) {
            int8_t scores[MAX_LETTERS] = {0};
            for (int b = 0; b < aaCount; b++) {
                scores[b] = mat[b * queryLength + i];
            }
            packScoreTable(scores, simd->pssm8[2 * i], simd->pssm8[2 * i + 1]);
        }
        return;
    }

    bias.assign(queryLength, 0);
    int minBias = 0;
    int maxBias = 0;
    if (aaBiasCorrection) {
        tmpBias.resize(queryLength);
        SubstitutionMatrix::calcLocalAaBiasCorrection(subMat, q->numSequence, queryLength, tmpBias.data(), aaBiasCorrectionScale);
        for (int i = 0; i < queryLength; i++) {
            int8_t b = static_cast<int8_t>((tmpBias[i] < 0.0) ? tmpBias[i] - 0.5 : tmpBias[i] + 0.5);
            bias[i] = b;
            minBias = std::min(minBias, static_cast<int>(b));
            maxBias = std::max(maxBias, static_cast<int>(b));
        }
    }

    const bool pssmFitsInt8 = (minSub + minBias >= -128 && maxSub + maxBias <= 127);
#ifdef SWIPE_USE_NEON
    // On NEON, vld1q_u8_x2/vld1q_s8_x2 + vqtbl2 lets both 8-bit and 16-bit AA share the pre-baked PSSM path
    if (!pssmFitsInt8) {
        startWord = 2;
        return;
    }
    startWord = gapsFitInt8 ? 0 : 1;
    for (int i = 0; i < queryLength; i++) {
        const int qa = q->numSequence[i];
        const int bi = bias[i];
        int8_t scores[MAX_LETTERS] = {0};
        for (int b = 0; b < alphabetSize; b++) {
            scores[b] = static_cast<int8_t>(subMat->subMatrix[b][qa] + bi);
        }
        packScoreTable(scores, simd->pssm8[2 * i], simd->pssm8[2 * i + 1]);
    }
#else
    if (minSub < -128 || maxSub > 127) {
        startWord = 2;
        return;
    }
    startWord = (pssmFitsInt8 && gapsFitInt8) ? 0 : 1;
    simd->query.assign(q->numSequence, q->numSequence + queryLength);
    simd->hasRowBias8 = false;
    simd->hasRowBias16 = false;
#endif
}

// Unified single-pass Block-Max (B=32) K=2 kernel for both signed 8-bit and unshifted 16-bit.
// Combines: fused vResetMask, AoS HE, exact S_min threshold, idle-lane sentinel, and sign-ext pssm8 reuse.
template <typename T, bool UsePssm>
void SwipeAligner::alignBlockMaxK2(const std::vector<size_t> &ids, const unsigned char *const *targets, const int *targetLengths, s_align *alignments, int minScore) {
    typedef SwipeOps<T> Op;
    typedef typename Op::BlkT BlkT;
    const int lanes = Op::LANES;
    const int qLen = queryLength;
    const simd_int *pssm = simd->pssm8;
    SwipeHePair *heCol = simd->heColumn;
    simd_int *hColPrev = simd->hColPrev;
#ifndef SWIPE_USE_NEON
    const unsigned char *rowLetters = simd->query.data();
    const simd_int *rowBias = (sizeof(T) == 1) ? simd->rowBias8 : simd->rowBias16;
    const simd_int *scoreLo = simd->scoreLo8;
    const simd_int *scoreHi = simd->scoreHi8;
    simd_int *colScores = simd->columnScores;
#endif

    const T initBest = static_cast<T>(Op::FLOOR + std::min(std::max(0, minScore - 1), Op::OVERFLOW_SCORE - Op::FLOOR - 1));
    const simd_int vFloor = Op::set(Op::FLOOR);
    const simd_int vZero = simdi_setzero();
    const simd_int vGapO = Op::set(gapOpen);
    const simd_int vGapE = Op::set(gapExtend);

    for (int i = 0; i < qLen; i++) {
        heCol[i].h = vFloor;
        heCol[i].e = vFloor;
    }

    long laneTargetId[Op::LANES];
    int laneColumn[Op::LANES];
    int laneColumns[Op::LANES];
    int laneBestCol[Op::LANES];
    int laneBestRow[Op::LANES];
    T laneBest[Op::LANES];
    for (int l = 0; l < lanes; l++) {
        laneTargetId[l] = -1;
        laneBest[l] = static_cast<T>(Op::OVERFLOW_SCORE); // idle-lane sentinel
    }

    size_t next = 0;
    int active = 0;
    unsigned char letters[2][Op::LANES];
    T colMax[2][Op::LANES];
    BlkT colBlk[2][Op::LANES];
    T resetMaskArr[Op::LANES];
    LaneIdx idx[2];

    while (true) {
        bool anyReset = false;
        memset(resetMaskArr, 0, sizeof(resetMaskArr));
        for (int l = 0; l < lanes; l++) {
            while (laneTargetId[l] < 0 && next < ids.size()) {
                size_t id = ids[next++];
                if (targetLengths[id] <= 0) {
                    continue;
                }
                laneTargetId[l] = static_cast<long>(id);
                laneColumn[l] = 0;
                laneColumns[l] = targetLengths[id];
                laneBest[l] = initBest;
                laneBestCol[l] = -1;
                laneBestRow[l] = -1;
                active++;
                resetMaskArr[l] = static_cast<T>(-1);
                anyReset = true;
            }
        }
        if (active == 0) {
            break;
        }

        for (int c = 0; c < 2; c++) {
            for (int l = 0; l < lanes; l++) {
                long id = laneTargetId[l];
                int col = laneColumn[l] + c;
                letters[c][l] = (id < 0 || col >= laneColumns[l]) ? 0 : targets[id][col];
            }
            idx[c] = Op::getLaneIndices(letters[c]);
#ifndef SWIPE_USE_NEON
            if (!UsePssm) {
                for (int a = 0; a < alphabetSize; a++) {
                    colScores[c * alphabetSize + a] = Op::lookupPair(scoreLo[a], scoreHi[a], idx[c]);
                }
            }
#endif
        }

        const simd_int vResetMask = anyReset ? simdi_loadu(reinterpret_cast<const simd_int *>(resetMaskArr)) : vZero;
        const simd_int vLaneBest = simdi_loadu(reinterpret_cast<const simd_int *>(laneBest));
        simd_int vColMax0 = vLaneBest, vColMax1 = vLaneBest;
        simd_int vColBlk0 = vZero, vColBlk1 = vZero;
        simd_int vHd0 = vFloor, vHd1 = vFloor, vF0 = vFloor, vF1 = vFloor;
#ifndef SWIPE_USE_NEON
        const simd_int *W0 = colScores;
        const simd_int *W1 = colScores + alphabetSize;
#endif
        const LaneIdx idx0 = idx[0], idx1 = idx[1];

        for (int blk = 0, b0 = 0; b0 < qLen; blk++, b0 += SWIPE_BLOCK_ROWS) {
            const int b1 = std::min(b0 + SWIPE_BLOCK_ROWS, qLen);
            simd_int vBlkMax0 = vFloor, vBlkMax1 = vFloor;
            for (int i = b0; i < b1; i++) {
                simd_int s0, s1;
#ifdef SWIPE_USE_NEON
                Op::lookupPssm2(pssm + 2 * i, idx0, idx1, s0, s1);
#else
                if (UsePssm) {
                    Op::lookupPssm2(pssm + 2 * i, idx0, idx1, s0, s1);
                } else {
                    const unsigned char qChar = rowLetters[i];
                    const simd_int rb = rowBias[i];
                    s0 = Op::addBias(W0[qChar], rb);
                    s1 = Op::addBias(W1[qChar], rb);
                }
#endif
                simd_int e = heCol[i].e;
                simd_int hl = heCol[i].h;
                if (anyReset) {
                    e = simdi8_blend(e, vFloor, vResetMask);
                    hl = simdi8_blend(hl, vFloor, vResetMask);
                }
                simd_int hBF0 = Op::max(Op::adds(vHd0, s0), e);
                simd_int h0 = Op::max(hBF0, vF0);
                simd_int e1 = Op::max(Op::gapSubs(e, vGapE), Op::gapSubs(h0, vGapO));
                vF0 = Op::max(Op::gapSubs(vF0, vGapE), Op::gapSubs(hBF0, vGapO));

                simd_int hBF1 = Op::max(Op::adds(vHd1, s1), e1);
                simd_int h1 = Op::max(hBF1, vF1);
                heCol[i].e = Op::max(Op::gapSubs(e1, vGapE), Op::gapSubs(h1, vGapO));
                heCol[i].h = h1;
                hColPrev[i] = h0;
                vF1 = Op::max(Op::gapSubs(vF1, vGapE), Op::gapSubs(hBF1, vGapO));

                vHd0 = hl;
                vHd1 = h0;
                vBlkMax0 = Op::max(vBlkMax0, h0);
                vBlkMax1 = Op::max(vBlkMax1, h1);
            }
            const simd_int vBlkId = Op::set(blk);
            vColBlk0 = simdi8_blend(vColBlk0, vBlkId, Op::gt(vBlkMax0, vColMax0));
            vColMax0 = Op::max(vColMax0, vBlkMax0);
            vColBlk1 = simdi8_blend(vColBlk1, vBlkId, Op::gt(vBlkMax1, vColMax1));
            vColMax1 = Op::max(vColMax1, vBlkMax1);
        }

        const bool imp0 = !simd_eq_all(vColMax0, vLaneBest);
        const bool imp1 = !simd_eq_all(vColMax1, vLaneBest);
        if (imp0) {
            simdi_storeu(reinterpret_cast<simd_int *>(colMax[0]), vColMax0);
            simdi_storeu(reinterpret_cast<simd_int *>(colBlk[0]), vColBlk0);
        }
        if (imp1) {
            simdi_storeu(reinterpret_cast<simd_int *>(colMax[1]), vColMax1);
            simdi_storeu(reinterpret_cast<simd_int *>(colBlk[1]), vColBlk1);
        }

        for (int c = 0; c < 2; c++) {
            const bool imp = (c == 0) ? imp0 : imp1;
            for (int l = 0; l < lanes; l++) {
                if (laneTargetId[l] < 0) {
                    continue;
                }
                if (imp && colMax[c][l] > laneBest[l]) {
                    const T cm = colMax[c][l];
                    laneBest[l] = cm;
                    laneBestCol[l] = laneColumn[l];
                    if (cm < Op::OVERFLOW_SCORE) {
                        int blk = static_cast<int>(colBlk[c][l]);
                        int found = -1;
                        while (blk * SWIPE_BLOCK_ROWS < qLen && found < 0) {
                            const int r0 = blk * SWIPE_BLOCK_ROWS;
                            const int r1 = std::min(r0 + SWIPE_BLOCK_ROWS, qLen);
                            for (int r = r0; r < r1; r++) {
                                const T hv = (c == 0)
                                    ? getLaneValue<T>(hColPrev + r, l)
                                    : getLaneValue<T>(&heCol[r].h, l);
                                if (hv == cm) {
                                    found = r;
                                    break;
                                }
                            }
                            blk += Op::BLK_WRAP;
                        }
                        laneBestRow[l] = found;
                    }
                }
                laneColumn[l]++;
                if (laneColumn[l] == laneColumns[l] || laneBest[l] >= Op::OVERFLOW_SCORE) {
                    s_align &a = alignments[laneTargetId[l]];
                    const int score = (laneBestCol[l] < 0) ? 0 : (static_cast<int>(laneBest[l]) - Op::FLOOR);
                    a.score1 = score;
                    a.dbEndPos1 = (score == 0) ? -1 : laneBestCol[l];
                    a.qEndPos1 = (score == 0) ? -1 : laneBestRow[l];
                    a.word = (laneBest[l] >= Op::OVERFLOW_SCORE) ? (Op::WORD + 1) : Op::WORD;
                    laneTargetId[l] = -1;
                    laneBest[l] = static_cast<T>(Op::OVERFLOW_SCORE);
                    active--;
                }
            }
        }
    }
}

void SwipeAligner::alignForward(size_t count, const unsigned char *const *targets, const int *targetLengths, s_align *alignments, int minScore) {
    s_align init = {};
    init.qStartPos1 = -1;
    init.dbStartPos1 = -1;
    init.qEndPos1 = -1;
    init.dbEndPos1 = -1;
    init.ref_end2 = -1;
    init.word = startWord;
    std::fill_n(alignments, count, init);

    for (int word = startWord; word < 2; word++) {
        targetIds.clear();
        for (size_t i = 0; i < count; i++) {
            if (alignments[i].word == word) {
                targetIds.push_back(i);
            }
        }
        if (targetIds.empty()) {
            continue;
        }
        const size_t lanes = static_cast<size_t>((word == 0) ? SwipeOps<int8_t>::LANES : SwipeOps<int16_t>::LANES);
        if (targetIds.size() > lanes) {
            SORT_SERIAL(targetIds.begin(), targetIds.end(), [targetLengths](size_t a, size_t b) {
                return targetLengths[a] > targetLengths[b];
            });
        }
        if (word == 0) {
#ifdef SWIPE_USE_NEON
            alignBlockMaxK2<int8_t, true>(targetIds, targets, targetLengths, alignments, minScore);
#else
            if (isProfile) {
                alignBlockMaxK2<int8_t, true>(targetIds, targets, targetLengths, alignments, minScore);
            } else {
                if (!simd->hasRowBias8) {
                    for (int i = 0; i < queryLength; i++) {
                        simd->rowBias8[i] = simdi8_set(static_cast<char>(bias[i]));
                    }
                    simd->hasRowBias8 = true;
                }
                alignBlockMaxK2<int8_t, false>(targetIds, targets, targetLengths, alignments, minScore);
            }
#endif
        } else {
#ifdef SWIPE_USE_NEON
            alignBlockMaxK2<int16_t, true>(targetIds, targets, targetLengths, alignments, minScore);
#else
            if (isProfile) {
                alignBlockMaxK2<int16_t, true>(targetIds, targets, targetLengths, alignments, minScore);
            } else {
                if (!simd->hasRowBias16) {
                    for (int i = 0; i < queryLength; i++) {
                        simd->rowBias16[i] = simdi16_set(static_cast<short>(bias[i]));
                    }
                    simd->hasRowBias16 = true;
                }
                alignBlockMaxK2<int16_t, false>(targetIds, targets, targetLengths, alignments, minScore);
            }
#endif
        }
    }
}
