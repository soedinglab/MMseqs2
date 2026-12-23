//
// Created by mad on 12/15/15.
//

#include "simd.h"
#include "FastSort.h"
#include "UngappedAlignment.h"

#include <algorithm>
#include <cstring>

#if defined(__GNUC__) || defined(__clang__)
#define UNGAPPED_ALWAYS_INLINE __attribute__((always_inline))
#define UNGAPPED_COLD __attribute__((noinline, cold))
#else
#define UNGAPPED_ALWAYS_INLINE
#define UNGAPPED_COLD
#endif

#if defined(UNGAPPED_HAS_PAIR32)
static const unsigned int POS_BATCH = 2u * UNGAPPED_SIMD_LANES;
static const unsigned int NEG_BATCH = 16u * UNGAPPED_SIMD_LANES;
#else
static const unsigned int POS_BATCH = UNGAPPED_SIMD_LANES;
static const unsigned int NEG_BATCH = 4u * UNGAPPED_SIMD_LANES;
#endif
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
// Keep random offset and sequence prefetches out of the L1 streaming path.
static const int UNGAPPED_PREFETCH_LOCALITY = 1;
#else
static const int UNGAPPED_PREFETCH_LOCALITY = 0;
#endif
static const size_t PROFILE_COL_STRIDE = 32u;
alignas(16) static const unsigned char ZERO_PAD_8[8] = { 31, 31, 31, 31, 31, 31, 31, 31 };

// Lanes are sorted by length; retired lanes point to the longest remaining slice so loads stay full-width.
struct LaneGroup {
    const unsigned char *ptrs[UNGAPPED_SIMD_LANES];
    alignas(16) unsigned int lens[UNGAPPED_SIMD_LANES];
    CounterResult *hits[UNGAPPED_SIMD_LANES];
    unsigned int count, active;
};

struct AlignCtx {
    const unsigned char *profile;
    const unsigned char *seqData;
    const size_t *seqOffsets;
    const unsigned char *seqDataEnd;
    const unsigned char *dbRemap;
    unsigned char **remapBuffer;
    unsigned int *remapBufferSize;
    unsigned int queryLen;
    CounterResult *rawHits[POS_BATCH];
    unsigned int rawDiag, rawCount;
    const unsigned char *readyPtrs[POS_BATCH];
    unsigned int readyLens[POS_BATCH];
    CounterResult *readyHits[POS_BATCH];
    unsigned int readyDiag, readyCount;
};

static inline void ensureRemapBuffer(unsigned char **buf, unsigned int *bufSize, unsigned int needed) {
    if (UNLIKELY(needed > *bufSize)) {
        *bufSize = std::max(needed, (*bufSize) * 2u);
        *buf = (unsigned char *)realloc(*buf, *bufSize);
    }
}

static inline void remapSeq(unsigned char *dst, const unsigned char *src,
                            unsigned int len, const unsigned char *remap) {
    for (unsigned int p = 0; p < len; ++p) {
        dst[p] = remap[src[p]];
    }
}

static inline int scalarKadane(const unsigned char *col, const unsigned char *seq,
                               unsigned int len, int s = 0, int bm = 0) {
    for (unsigned int p = 0; p < len; ++p) {
        s += (int)(int8_t)col[seq[p]];
        s = (s > 0) ? s : 0;
        bm = (s > bm) ? s : bm;
        col += PROFILE_COL_STRIDE;
    }
    return bm;
}

static inline int scoreDiagonal(const unsigned char *profile, unsigned int queryLen,
                                const unsigned char *dbPtr, unsigned int dbLen, int diag) {
    if (diag >= 0) {
        unsigned int d = (unsigned int)diag;
        return (d < queryLen)
            ? scalarKadane(profile + (size_t)d * PROFILE_COL_STRIDE, dbPtr, std::min(dbLen, queryLen - d))
            : 0;
    }
    unsigned int d = (unsigned int)(-diag);
    return (d < dbLen)
        ? scalarKadane(profile, dbPtr + d, std::min(dbLen - d, queryLen))
        : 0;
}

static int computeLongScore(const unsigned char *profile, unsigned int queryLen,
                            const unsigned char *dbPtr, unsigned int dbLen, unsigned short diagonal) {
    int totalMax = 0;
    const int lo = -(int)(1u + dbLen / 65536u);
    const int hi = (int)(queryLen / 65536u);
    for (int k = lo; k <= hi; ++k) {
        totalMax = std::max(totalMax, scoreDiagonal(profile, queryLen,
                                                    dbPtr, dbLen, k * 65536 + (int)diagonal));
    }
    return totalMax;
}

static inline void insertionSortU32(uint32_t *keys, unsigned int count) {
    for (unsigned int i = 1; i < count; ++i) {
        const uint32_t key = keys[i];
        if (keys[i - 1] > key) {
            unsigned int j = i;
            do {
                keys[j] = keys[j - 1];
                --j;
            } while (j > 0 && keys[j - 1] > key);
            keys[j] = key;
        }
    }
}

static inline void retireFinished(LaneGroup *g, unsigned int pos, const ungapped_vec_t vMax) {
    if (g->active < g->count && g->lens[g->active] <= pos) {
        alignas(16) unsigned char tmpMax[UNGAPPED_SIMD_LANES];
        ungapped_store(tmpMax, vMax);
        const unsigned char *longest = g->ptrs[g->count - 1];
        while (g->active < g->count && g->lens[g->active] <= pos) {
            unsigned int k = g->active++;
            g->hits[k]->count = (unsigned char)(tmpMax[k] ^ 0x80u);
            g->ptrs[k] = longest;
        }
    }
}

UNGAPPED_COLD static void scoreBlock8Safe(
        const LaneGroup *g, unsigned int pos, const unsigned char *prof32,
        ungapped_vec_t *vScore, ungapped_vec_t *vMax) {
    alignas(8) unsigned char tailBuf[UNGAPPED_SIMD_LANES][8];
    const unsigned char *tailPtrs[UNGAPPED_SIMD_LANES];
    for (unsigned int k = 0; k < UNGAPPED_SIMD_LANES; ++k) {
        tailPtrs[k] = ZERO_PAD_8;
    }
    unsigned int k = g->active;
    for (; k < g->count && pos + 8u > g->lens[k]; ++k) {
        memcpy(tailBuf[k], ZERO_PAD_8, 8);
        memcpy(tailBuf[k], g->ptrs[k] + pos, g->lens[k] - pos);
        tailPtrs[k] = tailBuf[k];
    }
    for (; k < g->count; ++k) {
        tailPtrs[k] = g->ptrs[k] + pos;
    }
    simdui8_score_block8(tailPtrs, NULL, 0, prof32, vScore, vMax);
}

static void finishTail(const LaneGroup *g, const unsigned char *profBase,
                       unsigned int pos, const ungapped_vec_t vScore, const ungapped_vec_t vMax) {
    if (g->active < g->count) {
        alignas(16) unsigned char curScore[UNGAPPED_SIMD_LANES];
        alignas(16) unsigned char curMax[UNGAPPED_SIMD_LANES];
        ungapped_store(curScore, vScore);
        ungapped_store(curMax, vMax);
        for (unsigned int k = g->active; k < g->count; ++k) {
            int m = scalarKadane(profBase + (size_t)pos * PROFILE_COL_STRIDE,
                                 g->ptrs[k] + pos, g->lens[k] - pos,
                                 (int)(curScore[k] ^ 0x80u), (int)(curMax[k] ^ 0x80u));
            g->hits[k]->count = (unsigned char)std::min(255, m);
        }
    }
}

template <unsigned int NG>
static inline UNGAPPED_ALWAYS_INLINE void stepGroupsSimd(
        const LaneGroup *grp, bool masked, unsigned int pos, const unsigned char *profCol,
        ungapped_vec_t *s0, ungapped_vec_t *m0, ungapped_vec_t *s1, ungapped_vec_t *m1) {
#if defined(UNGAPPED_HAS_PAIR32)
    if (NG == 2u) {
        simdui8_score_block32x8_neon(grp[0].ptrs, masked ? grp[0].lens : NULL,
                                     grp[NG - 1].ptrs, masked ? grp[NG - 1].lens : NULL,
                                     pos, profCol, s0, m0, s1, m1);
        return;
    }
#endif
    (void)s1; (void)m1;
    simdui8_score_block8(grp[0].ptrs, masked ? grp[0].lens : NULL, pos, profCol, s0, m0);
}

// Local copies ts/tm isolate the address-taking cold call so s0/m0/s1/m1 stay in SIMD registers.
static inline void stepSafeGroup(const LaneGroup *g, unsigned int pos, const unsigned char *profCol,
                                 ungapped_vec_t *s, ungapped_vec_t *m) {
    ungapped_vec_t ts = *s, tm = *m;
    scoreBlock8Safe(g, pos, profCol, &ts, &tm);
    *s = ts; *m = tm;
}

template <unsigned int NG>
static void scoreGroupsSimd(const unsigned char *profBase,
                            const unsigned char **ptrs, const unsigned int *lens,
                            CounterResult **hits, unsigned int count, bool alreadySorted,
                            const unsigned char *seqDataEnd) {
    LaneGroup grp[NG];
    for (unsigned int i = 0; i < NG; ++i) {
        grp[i].count = 0;
        grp[i].active = 0;
    }
    uint32_t keys[NG * UNGAPPED_SIMD_LANES];
    if (!alreadySorted) {
        for (unsigned int k = 0; k < count; ++k) {
            keys[k] = (lens[k] << 8) | k;
        }
        insertionSortU32(keys, count);
    }
    unsigned int maxLen = 0;
    for (unsigned int k = 0; k < count; ++k) {
        unsigned int idx = alreadySorted ? k : (keys[k] & 0xFFu);
        LaneGroup *g = &grp[(NG == 1u) ? 0u : (k & 1u)];
        unsigned int j = g->count++;
        g->ptrs[j] = ptrs[idx];
        g->lens[j] = lens[idx];
        g->hits[j] = hits[idx];
        maxLen = lens[idx];
    }
    for (unsigned int i = 0; i < NG; ++i) {
        LaneGroup *g = &grp[i];
        const unsigned char *longest = g->ptrs[g->count - 1];
        for (unsigned int k = g->count; k < UNGAPPED_SIMD_LANES; ++k) {
            g->ptrs[k] = longest;
            g->lens[k] = 0u;
        }
    }

    bool safeOverread = (seqDataEnd != NULL);
    if (safeOverread) {
        for (unsigned int k = 0; k < count; ++k) {
            if (UNLIKELY((size_t)(seqDataEnd - ptrs[k]) < (size_t)lens[k] + 7u)) {
                safeOverread = false;
                break;
            }
        }
    }

    // Store S as S - 128 so one signed saturating add clips exactly to [0, 255];
    // distinct scalar SIMD registers keep s0/m0/s1/m1 out of stack spills on ARM64.
    ungapped_vec_t s0 = ungapped_set1_epi8(-128), m0 = ungapped_set1_epi8(-128);
    ungapped_vec_t s1 = ungapped_set1_epi8(-128), m1 = ungapped_set1_epi8(-128);
    unsigned int pos = 0;

    while (grp[0].active < grp[0].count && (NG == 1u || grp[NG - 1].active < grp[NG - 1].count)) {
        unsigned int rem = grp[0].count - grp[0].active;
        unsigned int nextLen = grp[0].lens[grp[0].active];
        if (NG == 2u) {
            rem += grp[NG - 1].count - grp[NG - 1].active;
            nextLen = std::min(nextLen, grp[NG - 1].lens[grp[NG - 1].active]);
        }
        // Bail to scalar finishTail when only 1-2 long outlier lanes remain.
        if (UNLIKELY(rem <= 2u && maxLen > pos + 16u)) {
            break;
        }
        const unsigned int fastEnd = nextLen & ~7u;
        for (; pos < fastEnd; pos += 8u) {
            // Staggered +128 prefetch sweeps all lanes once every 8 blocks (64B cache line).
            const unsigned int pfPos = pos + 128u;
            const unsigned int pfStep = UNGAPPED_SIMD_LANES / 8u;
            const unsigned int pi = ((pos >> 3) * pfStep) & (UNGAPPED_SIMD_LANES - 1u);
            for (unsigned int i = 0; i < NG; ++i) {
                for (unsigned int t = 0; t < pfStep; ++t) {
                    if (pfPos < grp[i].lens[pi + t]) {
                        __builtin_prefetch(grp[i].ptrs[pi + t] + pfPos, 0, UNGAPPED_PREFETCH_LOCALITY);
                    }
                }
            }
            stepGroupsSimd<NG>(grp, false, pos, profBase + (size_t)pos * PROFILE_COL_STRIDE,
                               &s0, &m0, &s1, &m1);
        }
        if (nextLen != pos) {
            const unsigned char *profCol = profBase + (size_t)pos * PROFILE_COL_STRIDE;
            if (LIKELY(safeOverread)) {
                stepGroupsSimd<NG>(grp, true, pos, profCol, &s0, &m0, &s1, &m1);
            } else {
                stepSafeGroup(&grp[0], pos, profCol, &s0, &m0);
                if (NG == 2u) {
                    stepSafeGroup(&grp[NG - 1], pos, profCol, &s1, &m1);
                }
            }
            pos += 8u;
        }
        retireFinished(&grp[0], pos, m0);
        if (NG == 2u) {
            retireFinished(&grp[NG - 1], pos, m1);
        }
    }

    finishTail(&grp[0], profBase, pos, s0, m0);
    if (NG == 2u) {
        finishTail(&grp[NG - 1], profBase, pos, s1, m1);
    }
}

static void scoreBatchSimd(const unsigned char *profBase,
                           const unsigned char **ptrs, const unsigned int *lens,
                           CounterResult **hits, unsigned int count, bool alreadySorted,
                           const unsigned char *seqDataEnd) {
    if (count < 4u) {
        for (unsigned int k = 0; k < count; ++k) {
            int m = scalarKadane(profBase, ptrs[k], lens[k]);
            hits[k]->count = (unsigned char)std::min(255, m);
        }
        return;
    }
#if defined(UNGAPPED_HAS_PAIR32)
    if (count > UNGAPPED_SIMD_LANES) {
        scoreGroupsSimd<2u>(profBase, ptrs, lens, hits, count, alreadySorted, seqDataEnd);
        return;
    }
#endif
    scoreGroupsSimd<1u>(profBase, ptrs, lens, hits, count, alreadySorted, seqDataEnd);
}

static inline const unsigned char *prepareSlice(const AlignCtx *ctx, const unsigned char *slicePtr,
                                                unsigned int ovLen, unsigned int *remapOff) {
    if (UNLIKELY(ctx->dbRemap != NULL)) {
        unsigned char *dst = *ctx->remapBuffer + *remapOff;
        remapSeq(dst, slicePtr, ovLen, ctx->dbRemap);
        *remapOff += ovLen;
        return dst;
    }
    __builtin_prefetch(slicePtr, 0, UNGAPPED_PREFETCH_LOCALITY);
    if (ovLen > 64u) {
        __builtin_prefetch(slicePtr + 64u, 0, UNGAPPED_PREFETCH_LOCALITY);
    }
    return slicePtr;
}

// Uses standalone malloc/free because ctx->remapBuffer may already hold live slices mid-batch.
UNGAPPED_COLD static void scoreLongHit(
        const AlignCtx *ctx, const unsigned char *dbPtr,
        unsigned int dbLen, CounterResult *hit) {
    unsigned char *longTmp = NULL;
    if (ctx->dbRemap != NULL) {
        longTmp = (unsigned char *)malloc(dbLen);
        remapSeq(longTmp, dbPtr, dbLen, ctx->dbRemap);
        dbPtr = longTmp;
    }
    int m = computeLongScore(ctx->profile, ctx->queryLen, dbPtr, dbLen, hit->diagonal);
    free(longTmp);
    hit->count = (unsigned char)std::min(255, m);
}

static inline void scoreReady(AlignCtx *ctx) {
    if (ctx->readyCount > 0) {
        scoreBatchSimd(ctx->profile + (size_t)ctx->readyDiag * PROFILE_COL_STRIDE,
                       ctx->readyPtrs, ctx->readyLens, ctx->readyHits, ctx->readyCount,
                       false, ctx->seqDataEnd);
        ctx->readyCount = 0;
    }
}

static inline void resolvePos(AlignCtx *ctx, unsigned int uDiag,
                              CounterResult * const *hits, unsigned int cnt) {
    const unsigned char *seqData = ctx->seqData;
    const size_t *seqOffsets = ctx->seqOffsets;
    const unsigned int maxOvLen = ctx->queryLen - uDiag;
    if (UNLIKELY(ctx->dbRemap != NULL)) {
        ensureRemapBuffer(ctx->remapBuffer, ctx->remapBufferSize, cnt * maxOvLen);
    }
    unsigned int validCount = 0, remapOff = 0;
    for (unsigned int i = 0; i < cnt; ++i) {
        CounterResult *hit = hits[i];
        size_t off0 = seqOffsets[hit->id];
        unsigned int dbLen = (unsigned int)(seqOffsets[hit->id + 1] - off0);
        const unsigned char *dbPtr = seqData + off0;
        if (UNLIKELY(dbLen >= 32768u)) {
            scoreLongHit(ctx, dbPtr, dbLen, hit);
            continue;
        }
        unsigned int ovLen = std::min(dbLen, maxOvLen);
        if (UNLIKELY(ovLen == 0)) {
            continue;
        }
        ctx->readyPtrs[validCount] = prepareSlice(ctx, dbPtr, ovLen, &remapOff);
        ctx->readyLens[validCount] = ovLen;
        ctx->readyHits[validCount] = hit;
        ++validCount;
    }
    ctx->readyDiag = uDiag;
    ctx->readyCount = validCount;
}

static inline void submitPosBatch(AlignCtx *ctx, unsigned int uDiag,
                                  CounterResult **slot, unsigned int cnt) {
    if (UNLIKELY(ctx->dbRemap != NULL)) {
        resolvePos(ctx, uDiag, slot, cnt);
        scoreReady(ctx);
        return;
    }
    for (unsigned int k = 0; k < cnt; ++k) {
        __builtin_prefetch(ctx->seqOffsets + slot[k]->id, 0, UNGAPPED_PREFETCH_LOCALITY);
    }
    scoreReady(ctx);
    if (ctx->rawCount > 0) {
        resolvePos(ctx, ctx->rawDiag, ctx->rawHits, ctx->rawCount);
    }
    ctx->rawDiag = uDiag;
    ctx->rawCount = cnt;
    memcpy(ctx->rawHits, slot, cnt * sizeof(CounterResult *));
}

// Bounded counting sort for typical queries (< 4096); SORT_SERIAL fallback for long queries.
static void orderByLength(const unsigned int *lens, unsigned int count,
                          unsigned int queryLen, uint32_t *keys) {
    const unsigned int maxBuckets = 4096u;
    if (queryLen >= maxBuckets) {
        for (unsigned int k = 0; k < count; ++k) {
            keys[k] = (lens[k] << 16) | k;
        }
        SORT_SERIAL(keys, keys + count);
        return;
    }
    uint16_t next[maxBuckets];
    memset(next, 0, (queryLen + 1u) * sizeof(*next));
    for (unsigned int k = 0; k < count; ++k) {
        ++next[lens[k]];
    }
    unsigned int pos = 0;
    for (unsigned int len = 0; len <= queryLen; ++len) {
        const unsigned int n = next[len];
        next[len] = (uint16_t)pos;
        pos += n;
    }
    for (unsigned int k = 0; k < count; ++k) {
        keys[next[lens[k]]++] = k;
    }
}

// Batch non-positive diagonals (d <= 0, all starting at profBase + 0); overlap seqOffsets prefetches with scoreReady.
static void flushNegBuf(AlignCtx *ctx, CounterResult **negBuf, unsigned int negCount) {
    const unsigned char *seqData = ctx->seqData;
    const size_t *seqOffsets = ctx->seqOffsets;
    for (unsigned int i = 0; i < negCount; ++i) {
        __builtin_prefetch(seqOffsets + negBuf[i]->id, 0, UNGAPPED_PREFETCH_LOCALITY);
    }
    scoreReady(ctx);
    if (UNLIKELY(ctx->dbRemap != NULL)) {
        ensureRemapBuffer(ctx->remapBuffer, ctx->remapBufferSize, negCount * ctx->queryLen);
    }

    const unsigned char *rawPtrs[NEG_BATCH];
    unsigned int rawLens[NEG_BATCH];
    CounterResult *rawHits[NEG_BATCH];
    uint32_t sortKeys[NEG_BATCH];
    unsigned int validCount = 0, remapOff = 0;

    for (unsigned int i = 0; i < negCount; ++i) {
        CounterResult *hit = negBuf[i];
        size_t off0 = seqOffsets[hit->id];
        unsigned int dbLen = (unsigned int)(seqOffsets[hit->id + 1] - off0);
        const unsigned char *dbPtr = seqData + off0;
        if (UNLIKELY(dbLen >= 32768u)) {
            scoreLongHit(ctx, dbPtr, dbLen, hit);
            continue;
        }
        unsigned int dOff = (unsigned int)(-(int)(short)hit->diagonal);
        if (UNLIKELY(dOff >= dbLen)) {
            continue;
        }
        unsigned int ovLen = std::min(dbLen - dOff, ctx->queryLen);
        rawPtrs[validCount] = prepareSlice(ctx, dbPtr + dOff, ovLen, &remapOff);
        rawLens[validCount] = ovLen;
        rawHits[validCount] = hit;
        ++validCount;
    }

    if (validCount > POS_BATCH) {
        orderByLength(rawLens, validCount, ctx->queryLen, sortKeys);
        for (unsigned int base = 0; base < validCount; base += POS_BATCH) {
            unsigned int cnt = std::min(POS_BATCH, validCount - base);
            const unsigned char *bPtrs[POS_BATCH];
            unsigned int bLens[POS_BATCH];
            CounterResult *bHits[POS_BATCH];
            for (unsigned int k = 0; k < cnt; ++k) {
                unsigned int idx = sortKeys[base + k] & 0xFFFFu;
                bPtrs[k] = rawPtrs[idx];
                bLens[k] = rawLens[idx];
                bHits[k] = rawHits[idx];
            }
            scoreBatchSimd(ctx->profile, bPtrs, bLens, bHits, cnt, true, ctx->seqDataEnd);
        }
    } else {
        scoreBatchSimd(ctx->profile, rawPtrs, rawLens, rawHits, validCount, false, ctx->seqDataEnd);
    }
}

UngappedAlignment::UngappedAlignment(const unsigned int maxSeqLen,
                                     BaseMatrix *substitutionMatrix, SequenceLookup *sequenceLookup,
                                     const unsigned char *dbRemap)
        : queryLen(0), posMatches(NULL), posCounter(NULL), posBinCap(0),
          subMatrix(substitutionMatrix), sequenceLookup(sequenceLookup), dbRemap(dbRemap),
          remapBuffer(NULL), remapBufferSize(0) {
    profile = (unsigned char *)malloc_simd_int(PROFILE_COL_STRIDE * ((size_t)maxSeqLen + 8u));
}

UngappedAlignment::~UngappedAlignment() {
    delete[] posMatches;
    delete[] posCounter;
    free(profile);
    free(remapBuffer);
}

void UngappedAlignment::align(CounterResult *results, size_t resultSize) {
    const unsigned int qLen = queryLen;
    if (UNLIKELY(qLen == 0 || resultSize == 0)) {
        return;
    }
    if (UNLIKELY(qLen >= 32768u)) {
        for (size_t i = 0; i < resultSize; ++i) {
            if (results[i].count == 0) {
                results[i].count = (unsigned char)std::min(255, scoreSingelSequenceByCounterResult(results[i]));
            }
        }
        return;
    }

    if (UNLIKELY(qLen > posBinCap)) {
        delete[] posMatches;
        delete[] posCounter;
        posBinCap = std::max(qLen, std::max(posBinCap * 2u, 256u));
        posMatches = new CounterResult *[(size_t)posBinCap * POS_BATCH];
        posCounter = new unsigned char[posBinCap];
        memset(posCounter, 0, posBinCap * sizeof(unsigned char));
    }

    const unsigned char *seqData = (const unsigned char *)sequenceLookup->getData();
    const size_t *seqOffsets = sequenceLookup->getOffsets();
    const int64_t seqDataSize = sequenceLookup->getDataSize();

    AlignCtx ctx;
    ctx.profile = profile;
    ctx.seqData = seqData;
    ctx.seqOffsets = seqOffsets;
    ctx.seqDataEnd = (dbRemap == NULL && seqDataSize > 0) ? (seqData + (size_t)seqDataSize) : NULL;
    ctx.dbRemap = dbRemap;
    ctx.remapBuffer = &remapBuffer;
    ctx.remapBufferSize = &remapBufferSize;
    ctx.queryLen = qLen;
    ctx.rawDiag = 0;
    ctx.rawCount = 0;
    ctx.readyDiag = 0;
    ctx.readyCount = 0;

    CounterResult *negBuf[NEG_BATCH];
    unsigned int negCount = 0;

    for (size_t i = 0; i < resultSize; ++i) {
        if (results[i].count != 0) {
            continue;
        }
        const int d = (int)(short)results[i].diagonal;
        if (d <= 0) {
            negBuf[negCount++] = &results[i];
            if (negCount == NEG_BATCH) {
                flushNegBuf(&ctx, negBuf, NEG_BATCH);
                negCount = 0;
            }
        } else if (LIKELY((unsigned int)d < qLen)) {
            const unsigned int uDiag = (unsigned int)d;
            CounterResult **slot = posMatches + (size_t)uDiag * POS_BATCH;
            unsigned char c = posCounter[uDiag];
            slot[c++] = &results[i];
            if (c == POS_BATCH) {
                submitPosBatch(&ctx, uDiag, slot, POS_BATCH);
                posCounter[uDiag] = 0;
            } else {
                posCounter[uDiag] = c;
            }
        } else {
            // d >= qLen can still overlap if dbLen >= 32768 caused the 16-bit diagonal to wrap modulo 65536.
            size_t off0 = seqOffsets[results[i].id];
            unsigned int dbLen = (unsigned int)(seqOffsets[results[i].id + 1] - off0);
            if (UNLIKELY(dbLen >= 32768u)) {
                scoreLongHit(&ctx, seqData + off0, dbLen, &results[i]);
            }
        }
    }

    if (negCount > 0) {
        flushNegBuf(&ctx, negBuf, negCount);
    }
    for (unsigned int d = 1; d < qLen; ++d) {
        unsigned char c = posCounter[d];
        if (c > 0) {
            submitPosBatch(&ctx, d, posMatches + (size_t)d * POS_BATCH, c);
            posCounter[d] = 0;
        }
    }
    scoreReady(&ctx);
    if (ctx.rawCount > 0) {
        resolvePos(&ctx, ctx.rawDiag, ctx.rawHits, ctx.rawCount);
        scoreReady(&ctx);
    }
}

void UngappedAlignment::createProfile(Sequence *seq,
                                      float *biasCorrection,
                                      const unsigned char *numSeqOverride) {
    const int qLen = seq->L;
    queryLen = (unsigned int)qLen;
    unsigned char * const prof = profile;
    memset(prof, 0, ((size_t)qLen + 8u) * PROFILE_COL_STRIDE);

    if (Parameters::isEqualDbtype(seq->getSequenceType(), Parameters::DBTYPE_HMM_PROFILE)) {
        const int8_t *profile_aln = seq->getAlignmentProfile();
        for (int pos = 0; pos < qLen; pos++) {
            unsigned char *col = prof + (size_t)pos * PROFILE_COL_STRIDE;
            for (size_t aa = 0; aa < Sequence::PROFILE_AA_SIZE; aa++) {
                col[aa] = (unsigned char)(signed char)profile_aln[aa * qLen + pos];
            }
        }
    } else {
        const unsigned char *numSeq = (numSeqOverride != NULL) ? numSeqOverride : seq->numSequence;
        const int alphSize = subMatrix->alphabetSize;
        short ** const subMat = subMatrix->subMatrix;
        for (int pos = 0; pos < qLen; pos++) {
            signed char corr = 0;
            if (biasCorrection != NULL) {
                float aaCorrBias = biasCorrection[pos];
                corr = (signed char)((aaCorrBias < 0.0) ? (aaCorrBias / 4 - 0.5) : (aaCorrBias / 4 + 0.5));
            }
            const short *row = subMat[numSeq[pos]];
            unsigned char *col = prof + (size_t)pos * PROFILE_COL_STRIDE;
            for (int i = 0; i < alphSize; i++) {
                col[i] = (unsigned char)(signed char)(row[i] + corr);
            }
        }
    }
}

int UngappedAlignment::scoreSingelSequenceByCounterResult(CounterResult &result) {
    std::pair<const unsigned char *, const unsigned int> dbSeq = sequenceLookup->getSequence(result.id);
    if (dbRemap != NULL) {
        ensureRemapBuffer(&remapBuffer, &remapBufferSize, dbSeq.second);
        remapSeq(remapBuffer, dbSeq.first, dbSeq.second, dbRemap);
        dbSeq.first = remapBuffer;
    }
    return scoreSingleSequence(dbSeq, result.diagonal, 0);
}

int UngappedAlignment::scoreSingleSequence(std::pair<const unsigned char *, const unsigned int> dbSeq,
                                           unsigned short diagonal,
                                           unsigned short /*minDistToDiagonal*/) {
    if (queryLen >= 32768u || dbSeq.second >= 32768u) {
        return computeLongScore(profile, queryLen, dbSeq.first, dbSeq.second, diagonal);
    }
    return scoreDiagonal(profile, queryLen, dbSeq.first, dbSeq.second, (int)(short)diagonal);
}
