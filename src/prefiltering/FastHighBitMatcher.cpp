#include "FastHighBitMatcher.h"
#include "FastSort.h"
#include "Util.h"
#include "simd.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <new>

// Intrusive chunk header at the start of every chunkBytes-aligned chunk inside a 4 MiB slab.
// Any live bin pointer `ptr` in [chunkBase + 20 .. chunkBase + chunkBytes] recovers its header
// via `(uintptr_t(ptr) - 1) & ~chunkAlignmentMask`, and `(uintptr_t(ptr) & chunkAlignmentMask) == 0`
// signals an empty or full bin (triggering allocateChunkAndStore).
struct alignas(16) FastHighBitChunk {
    FastHighBitChunk *prev;
    uint32_t chunkCount;
    uint32_t compactAt;
};

enum { PREFETCH_LOCALITY = 2, ENTRY_PREFETCH_DISTANCE = 48 };
static const size_t CHUNK_HEADER_ELEMENTS = sizeof(FastHighBitChunk) / sizeof(uint32_t);
static const size_t MAX_CHUNK_ELEMENTS = 2048u;
static const size_t SLAB_ELEMENTS = (size_t)1 << 20; // 4 MiB
static const size_t SLAB_BYTES = SLAB_ELEMENTS * sizeof(uint32_t);
static const size_t SLAB_ALIGNMENT = MAX_CHUNK_ELEMENTS * sizeof(uint32_t); // 8 KiB

static_assert(sizeof(CounterResult) == 8 && alignof(CounterResult) == 8, "CounterResult must be 8B aligned");
static_assert((SLAB_ELEMENTS % MAX_CHUNK_ELEMENTS) == 0, "SLAB_ELEMENTS must be a multiple of MAX_CHUNK_ELEMENTS");

// Process-wide refcounted pool of 4 MiB THP-advised slabs shared across active matchers.
// Retained free slabs are capped by slabPoolMaxFree (sum of per-matcher budgets) so spikes
// from dense queries are released back to the allocator immediately after the query finishes.
static std::mutex slabPoolMutex;
static std::vector<unsigned char *> slabPoolFree;
static size_t slabPoolActive = 0;
static size_t slabPoolMaxFree = 0;

static unsigned char *acquireSlab() {
    {
        std::lock_guard<std::mutex> lock(slabPoolMutex);
        if (!slabPoolFree.empty()) {
            unsigned char *slab = slabPoolFree.back();
            slabPoolFree.pop_back();
            return slab;
        }
    }
    unsigned char *slab = (unsigned char *)mem_align(SLAB_ALIGNMENT, SLAB_BYTES);
    Util::adviseHugePages(slab, SLAB_BYTES);
    return slab;
}

static void releaseSlabs(std::vector<unsigned char *> &owned, size_t threadPoolCap, bool detach) {
    if (!detach && owned.size() <= 1u) {
        return;
    }
    std::vector<unsigned char *> toFree;
    {
        std::lock_guard<std::mutex> lock(slabPoolMutex);
        if (detach) {
            slabPoolMaxFree -= threadPoolCap;
            --slabPoolActive;
        }
        const size_t keep = detach ? 0u : 1u;
        for (size_t i = keep; i < owned.size(); ++i) {
            if (slabPoolFree.size() < slabPoolMaxFree) {
                slabPoolFree.push_back(owned[i]);
            } else {
                toFree.push_back(owned[i]);
            }
        }
        owned.resize(keep);
        while (slabPoolFree.size() > slabPoolMaxFree) {
            toFree.push_back(slabPoolFree.back());
            slabPoolFree.pop_back();
        }
        if (detach && slabPoolActive == 0) {
            toFree.insert(toFree.end(), slabPoolFree.begin(), slabPoolFree.end());
            slabPoolFree.clear();
        }
    }
    for (size_t i = 0; i < toFree.size(); ++i) {
        free(toFree[i]);
    }
}

static inline FastHighBitChunk *chunkFromBinPtr(uint32_t *binPtr, uintptr_t alignMask) {
    return (FastHighBitChunk *)(((uintptr_t)binPtr - 1u) & ~alignMask);
}

static inline uint32_t *chunkPayload(FastHighBitChunk *chunk) {
    return (uint32_t *)(chunk + 1);
}

static inline size_t chunkPayloadCapacity(uintptr_t alignMask) {
    return ((alignMask + 1u) / sizeof(uint32_t)) - CHUNK_HEADER_ELEMENTS;
}

static __attribute__((noinline)) void *growBuffer(
        void *ptr, size_t *cap, size_t need, size_t elemSize, size_t minCap, const char *errMsg) {
    const size_t hardMax = SIZE_MAX / elemSize;
    if (need > hardMax) {
        Util::checkAllocation(NULL, errMsg);
    }
    const size_t c = *cap;
    const size_t step = (c == 0) ? minCap : ((c >= ((size_t)1 << 21)) ? (c >> 1) : c);
    const size_t newCap = std::max(need, (step <= hardMax - c) ? (c + step) : hardMax);
    void *grown = realloc(ptr, newCap * elemSize);
    Util::checkAllocation(grown, errMsg);
    *cap = newCap;
    return grown;
}

static inline void ensureTmpBuf(uint32_t **buf, size_t *cap, size_t need) {
    if (UNLIKELY(need > *cap)) {
        *buf = (uint32_t *)growBuffer(*buf, cap, need, sizeof(uint32_t), 16384u,
                                      "Cannot allocate tmpElementBuffer memory in FastHighBitMatcher");
    }
}

static inline void trimBuffer(uint32_t **ptr, size_t *cap, size_t limit) {
    if (*cap > limit) {
        free(*ptr);
        *ptr = NULL;
        *cap = 0;
    }
}

static inline void prepareOutputBin(
        CounterResult *&output, size_t &outputSize, size_t &doubleCount, size_t &flushedEnd,
        size_t flushThreshold, FastHighBitMatcher::FlushFn onFlush, void *flushCtx, size_t maxNew) {
    const size_t limit = std::max(flushThreshold, flushedEnd + 262144u);
    if (UNLIKELY(doubleCount + maxNew > limit) && onFlush != NULL && doubleCount > flushedEnd) {
        doubleCount = flushedEnd = onFlush(flushCtx, flushedEnd, doubleCount);
    }
    if (UNLIKELY(outputSize - doubleCount < maxNew)) {
        output = (CounterResult *)growBuffer(
            output, &outputSize, doubleCount + maxNew, sizeof(CounterResult), 262144u,
            "Cannot allocate foundDiagonals memory in FastHighBitMatcher");
    }
}

struct ScoreAccumulator {
    uint32_t bestDiagonalScore;
    uint16_t bestDiagonal;
    uint8_t totalScore;
};

// Diagonal 0 matches on 1 hit; non-zero diagonals require >= 2 hits and contribute (runLen - 1).
static inline void accumulateDiagonal(
        ScoreAccumulator *acc, unsigned short diagonal, uint32_t runLength) {
    const uint32_t minNeeded = (uint32_t)(diagonal != 0);
    if (runLength <= minNeeded) {
        return;
    }
    const uint32_t contrib = runLength - minNeeded;
    if (contrib > acc->bestDiagonalScore || (contrib == acc->bestDiagonalScore && diagonal < acc->bestDiagonal)) {
        acc->bestDiagonalScore = contrib;
        acc->bestDiagonal = diagonal;
    }
    const uint32_t capped = std::min<uint32_t>(contrib, 255u);
    acc->totalScore = (uint8_t)std::min<uint32_t>((uint32_t)acc->totalScore + capped, 255u);
}

static inline __attribute__((always_inline)) void prefetchIndexEntries(const IndexEntryLocal *entries, size_t entryCount) {
    const char *firstByte = (const char *)entries;
    const size_t byteLen = ((entryCount > 64u) ? 64u : entryCount) * sizeof(IndexEntryLocal);
    size_t offset = 0;
    do {
        __builtin_prefetch(firstByte + offset, 0, PREFETCH_LOCALITY);
        offset += 64u;
    } while (offset < byteLen);
    __builtin_prefetch(firstByte + byteLen - 1u, 0, PREFETCH_LOCALITY);
}

// 3-pass O(N) counting scatter grouping entries by localId using idle duplicateBitArray (`(writeOffset << 32) | count`).
static inline uint32_t countLocalIds(
        uint64_t * __restrict dupBits, uint16_t * __restrict activeIds, uint32_t activeCount,
        const uint32_t * __restrict entries, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        const uint32_t localId = entries[i] >> 16;
        const uint64_t prev = dupBits[localId];
        activeIds[activeCount] = (uint16_t)localId;
        activeCount += (prev == 0);
        dupBits[localId] = prev + 1u;
    }
    return activeCount;
}

static inline void buildLocalIdOffsets(
        uint64_t * __restrict dupBits, const uint16_t * __restrict activeIds, uint32_t activeCount) {
    for (uint32_t a = 0, off = 0; a < activeCount; ++a) {
        const uint32_t id = activeIds[a];
        const uint32_t cnt = (uint32_t)dupBits[id];
        dupBits[id] = ((uint64_t)off << 32) | cnt;
        off += cnt;
    }
}

static inline void scatterLocalIds(
        uint64_t * __restrict dupBits, uint32_t * __restrict dst,
        const uint32_t * __restrict entries, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        const uint32_t e = entries[i];
        const uint32_t localId = e >> 16;
        const uint64_t state = dupBits[localId];
        dupBits[localId] = state + (1ULL << 32);
        dst[state >> 32] = e;
    }
}

static inline uint32_t markSeenBit(uint64_t * __restrict dupBits, uint32_t e) {
    const uint32_t id = e >> 16;
    const uint64_t bit = 1ULL << (e & 63u);
    const uint64_t prev = dupBits[id];
    dupBits[id] = prev | bit;
    return (uint32_t)((prev & bit) != 0) | (uint32_t)((e & 0xFFFFu) == 0);
}

static inline uint32_t testHitBit(const uint64_t * __restrict dupBits, uint32_t e) {
    return (uint32_t)((dupBits[e >> 16] >> (e & 63u)) & 1ULL);
}

template<bool MarkSeen>
static inline size_t compactChunks(
        FastHighBitChunk *tailChunk, size_t tailEntries, size_t payloadElements,
        uint64_t * __restrict dupBits, uint32_t * __restrict tmpBuf) {
    size_t outCount = 0;
    size_t chunkLen = tailEntries;
    for (FastHighBitChunk *chunk = tailChunk; chunk != NULL; chunk = chunk->prev, chunkLen = payloadElements) {
        if (chunk->prev != NULL) {
            __builtin_prefetch(chunk->prev, 0, MarkSeen ? PREFETCH_LOCALITY : 0);
            __builtin_prefetch(chunkPayload(chunk->prev) + 16, 0, MarkSeen ? PREFETCH_LOCALITY : 0);
        }
        const uint32_t * __restrict p = chunkPayload(chunk);
        const size_t n4 = chunkLen & ~(size_t)3;
        size_t n = 0;
        for (; n < n4; n += 4) {
            const uint32_t e0 = p[n], e1 = p[n + 1], e2 = p[n + 2], e3 = p[n + 3];
            const uint32_t k0 = MarkSeen ? markSeenBit(dupBits, e0) : testHitBit(dupBits, e0);
            const uint32_t k1 = MarkSeen ? markSeenBit(dupBits, e1) : testHitBit(dupBits, e1);
            const uint32_t k2 = MarkSeen ? markSeenBit(dupBits, e2) : testHitBit(dupBits, e2);
            const uint32_t k3 = MarkSeen ? markSeenBit(dupBits, e3) : testHitBit(dupBits, e3);
            const uint32_t k01 = k0 + k1;
            uint32_t *dst = tmpBuf + outCount;
            dst[0] = e0;
            dst[k0] = e1;
            dst[k01] = e2;
            dst[k01 + k2] = e3;
            outCount += k01 + k2 + k3;
        }
        for (; n < chunkLen; ++n) {
            const uint32_t e = p[n];
            tmpBuf[outCount] = e;
            outCount += MarkSeen ? markSeenBit(dupBits, e) : testHitBit(dupBits, e);
        }
    }
    return outCount;
}

FastHighBitMatcher::FastHighBitMatcher(size_t dbSize, bool computeTotalScore)
        : computeTotalScore(computeTotalScore), currentSlabOffset(SLAB_BYTES) {
    static_assert(sizeof(FastHighBitChunk) == 16 && sizeof(DiagCount) == 8, "Unexpected header/diag-count size");
    // Keep duplicateBitArray (8B * 2^binShift) in L2 and bit 31 free for simdi32_dedup4_128 up to 160M targets.
    binShift = (dbSize <= (1ULL << 26)) ? 14u : ((dbSize <= (1ULL << 27) + (1ULL << 25)) ? 15u : 16u);
    duplicateBitArraySize = (size_t)1 << binShift;
    const size_t numBins = (dbSize == 0) ? 1u : (((dbSize - 1u) >> binShift) + 1u);

    // Shrink chunk size when numBins is large to keep the initial per-bin footprint within 16 MiB.
    size_t chunkElementCount = MAX_CHUNK_ELEMENTS;
    while (chunkElementCount > 128u && numBins * chunkElementCount > 4u * SLAB_ELEMENTS) {
        chunkElementCount >>= 1;
    }
    chunkAlignmentMask = (uintptr_t)(chunkElementCount * sizeof(uint32_t) - 1u);
    // Compact a bin once it accumulates ~16 entries per target to bound dense-query chunk growth.
    compactTriggerChunks = (uint32_t)((duplicateBitArraySize * 16u) / (chunkElementCount - CHUNK_HEADER_ELEMENTS));
    // Retain up to [16 MiB .. 256 MiB] of pooled slabs per active thread (scaled at 12B * dbSize).
    const size_t dbScaledSlabs = (dbSize * 3u * sizeof(uint32_t) + SLAB_BYTES - 1u) / SLAB_BYTES;
    maxRetainedPoolSlabs = std::min<size_t>(std::max<size_t>(4u, dbScaledSlabs), 64u);

    bins.assign(numBins, NULL);
    duplicateBitArray.assign(duplicateBitArraySize, 0);
    // +1 sentinel slot so branchless activeIds[activeCount] = localId stays in bounds
    activeLocalIds.resize(duplicateBitArraySize + 1u);
    std::lock_guard<std::mutex> lock(slabPoolMutex);
    ++slabPoolActive;
    slabPoolMaxFree += maxRetainedPoolSlabs;
}

FastHighBitMatcher::~FastHighBitMatcher() {
    releaseSlabs(slabs, maxRetainedPoolSlabs, true);
    free(tmpElementBuffer);
    free(dedupTable);
}

// Mid-query compaction (or end-of-query tail fold into binDiagCounts[bin]) for a heavy bin:
// caps duplicate copies per diagonal (!computeTotalScore) or merges exact (entry, count) runs
// into binDiagCounts[bin] (computeTotalScore) so diagonal selection is invariant to compaction/splitting.
void __attribute__((noinline)) FastHighBitMatcher::compactBin(size_t bin) {
    uint32_t *binPtr = bins[bin];
    FastHighBitChunk *tailChunk = chunkFromBinPtr(binPtr, chunkAlignmentMask);
    const size_t payloadElements = chunkPayloadCapacity(chunkAlignmentMask);
    const size_t tailEntries = (size_t)(binPtr - chunkPayload(tailChunk));
    const size_t currBinSize = ((size_t)tailChunk->chunkCount - 1u) * payloadElements + tailEntries;
    ensureTmpBuf(&tmpElementBuffer, &tmpElementBufferSize, currBinSize);

    uint64_t * __restrict dupBits = duplicateBitArray.data();
    uint16_t * __restrict activeIds = activeLocalIds.data();
    uint32_t * __restrict groupedEntries = tmpElementBuffer;
    uint32_t activeCount = 0;
    size_t len = tailEntries;
    for (FastHighBitChunk *c = tailChunk; c != NULL; c = c->prev, len = payloadElements) {
        activeCount = countLocalIds(dupBits, activeIds, activeCount, chunkPayload(c), len);
    }
    if (computeTotalScore && activeCount > 1u) {
        SORT_SERIAL(activeIds, activeIds + activeCount);
    }
    buildLocalIdOffsets(dupBits, activeIds, activeCount);
    len = tailEntries;
    for (FastHighBitChunk *c = tailChunk; c != NULL; c = c->prev, len = payloadElements) {
        scatterLocalIds(dupBits, groupedEntries, chunkPayload(c), len);
    }

    size_t keptCount = 0;
    if (computeTotalScore) {
        if (binDiagCounts.empty()) {
            binDiagCounts.resize(bins.size());
        }
        std::vector<DiagCount> &oldVec = binDiagCounts[bin];
        std::vector<DiagCount> merged;
        merged.reserve(oldVec.size() + activeCount);
        size_t oldIdx = 0;
        const size_t oldSize = oldVec.size();
        for (uint32_t a = 0, groupOffset = 0; a < activeCount; ++a) {
            const uint32_t localId = activeIds[a];
            const uint32_t localCount = (uint32_t)dupBits[localId];
            dupBits[localId] = 0;
            uint32_t *localEntries = groupedEntries + groupOffset;
            groupOffset += localCount;
            if (localCount == 2u) {
                if (localEntries[0] > localEntries[1]) {
                    std::swap(localEntries[0], localEntries[1]);
                }
            } else if (localCount > 2u) {
                SORT_SERIAL(localEntries, localEntries + localCount);
            }
            for (uint32_t i = 0, runEnd; i < localCount; i = runEnd) {
                const uint32_t entry = localEntries[i];
                for (runEnd = i + 1u; runEnd < localCount && localEntries[runEnd] == entry; ++runEnd) {}
                uint32_t runLen = runEnd - i;
                while (oldIdx < oldSize && oldVec[oldIdx].entry < entry) {
                    merged.push_back(oldVec[oldIdx++]);
                }
                if (oldIdx < oldSize && oldVec[oldIdx].entry == entry) {
                    const uint32_t prev = oldVec[oldIdx++].count;
                    runLen = (runLen > UINT32_MAX - prev) ? UINT32_MAX : (runLen + prev);
                }
                merged.push_back({ entry, runLen });
            }
        }
        while (oldIdx < oldSize) {
            merged.push_back(oldVec[oldIdx++]);
        }
        oldVec.swap(merged);
    } else {
        for (uint32_t a = 0, groupOffset = 0; a < activeCount; ++a) {
            const uint32_t localId = activeIds[a];
            const uint32_t localCount = (uint32_t)dupBits[localId];
            dupBits[localId] = 0;
            uint32_t *localEntries = groupedEntries + groupOffset;
            groupOffset += localCount;
            if (localCount == 2u) {
                if (localEntries[0] > localEntries[1]) {
                    std::swap(localEntries[0], localEntries[1]);
                }
            } else if (localCount > 2u) {
                SORT_SERIAL(localEntries, localEntries + localCount);
            }
            for (uint32_t i = 0, runEnd; i < localCount; i = runEnd) {
                const uint32_t entry = localEntries[i];
                for (runEnd = i + 1u; runEnd < localCount && localEntries[runEnd] == entry; ++runEnd) {}
                const unsigned short diagonal = (unsigned short)entry;
                const uint32_t runLen = runEnd - i;
                groupedEntries[keptCount++] = entry;
                if (diagonal != 0 && runLen >= 2u) {
                    groupedEntries[keptCount++] = entry;
                }
            }
        }
    }

    bins[bin] = NULL;
    FastHighBitChunk *availableChunks = tailChunk;
    FastHighBitChunk *compactedTail = NULL;
    uint32_t keptChunks = 0;
    for (size_t off = 0; off < keptCount; off += payloadElements) {
        FastHighBitChunk *chunk = availableChunks;
        availableChunks = availableChunks->prev;
        chunk->prev = compactedTail;
        compactedTail = chunk;
        uint32_t *dst = chunkPayload(chunk);
        const size_t copyLen = std::min(payloadElements, keptCount - off);
        memcpy(dst, groupedEntries + off, copyLen * sizeof(uint32_t));
        bins[bin] = dst + copyLen;
        ++keptChunks;
    }
    if (compactedTail != NULL) {
        compactedTail->chunkCount = keptChunks;
        compactedTail->compactAt = std::max(compactTriggerChunks, keptChunks * 2u);
    }
    while (availableChunks != NULL) {
        FastHighBitChunk *next = availableChunks->prev;
        availableChunks->prev = freeChunkHead;
        freeChunkHead = availableChunks;
        availableChunks = next;
    }
}

size_t __attribute__((noinline)) FastHighBitMatcher::emitGroupedBin(
        unsigned int binBaseSeqId, size_t elementCount, CounterResult * __restrict dst) {
    ensureTmpBuf(&tmpElementBuffer, &tmpElementBufferSize, elementCount * 2u);
    uint64_t * __restrict dupBits = duplicateBitArray.data();
    uint16_t * __restrict activeIds = activeLocalIds.data();
    uint32_t * __restrict src = tmpElementBuffer;
    uint32_t * __restrict grouped = src + elementCount;
    const uint32_t activeCount = countLocalIds(dupBits, activeIds, 0, src, elementCount);
    buildLocalIdOffsets(dupBits, activeIds, activeCount);
    scatterLocalIds(dupBits, grouped, src, elementCount);

    const bool totalScore = computeTotalScore;
    size_t emitted = 0;
    for (uint32_t a = 0, groupOffset = 0; a < activeCount; ++a) {
        const uint32_t localId = activeIds[a];
        const uint32_t localCount = (uint32_t)dupBits[localId];
        dupBits[localId] = 0;
        uint32_t *localEntries = grouped + groupOffset;
        groupOffset += localCount;
        if (localCount > 2u) {
            SORT_SERIAL(localEntries, localEntries + localCount);
        }
        const unsigned int seqId = binBaseSeqId | localId;
        ScoreAccumulator acc = { 0, 0, 0 };
        for (uint32_t i = 0, runEnd; i < localCount; i = runEnd) {
            const uint32_t entry = localEntries[i];
            for (runEnd = i + 1u; runEnd < localCount && localEntries[runEnd] == entry; ++runEnd) {}
            const unsigned short diagonal = (unsigned short)entry;
            const uint32_t runLen = runEnd - i;
            if (!totalScore) {
                if (diagonal == 0 || runLen >= 2u) {
                    dst[emitted++] = { seqId, diagonal, 0, 0 };
                }
            } else {
                accumulateDiagonal(&acc, diagonal, runLen);
            }
        }
        if (totalScore && acc.totalScore > 0) {
            dst[emitted++] = { seqId, acc.bestDiagonal, acc.totalScore, 0 };
        }
    }
    return emitted;
}

void __attribute__((noinline)) FastHighBitMatcher::allocateChunkAndStore(size_t bin, uint32_t packedEntry) {
    uint32_t *binPtr = bins[bin];
    FastHighBitChunk *prevChunk = (binPtr != NULL) ? chunkFromBinPtr(binPtr, chunkAlignmentMask) : NULL;
    if (prevChunk != NULL && prevChunk->chunkCount >= prevChunk->compactAt) {
        compactBin(bin);
        binPtr = bins[bin];
        if (((uintptr_t)binPtr & chunkAlignmentMask) != 0) {
            *binPtr++ = packedEntry;
            bins[bin] = binPtr;
            return;
        }
        prevChunk = (binPtr != NULL) ? chunkFromBinPtr(binPtr, chunkAlignmentMask) : NULL;
    }

    FastHighBitChunk *newChunk;
    if (freeChunkHead != NULL) {
        newChunk = freeChunkHead;
        freeChunkHead = newChunk->prev;
    } else {
        if (currentSlabOffset >= SLAB_BYTES) {
            slabs.push_back(acquireSlab());
            currentSlabOffset = 0;
        }
        newChunk = new (slabs.back() + currentSlabOffset) FastHighBitChunk;
        currentSlabOffset += chunkAlignmentMask + 1u;
    }
    newChunk->prev = prevChunk;
    newChunk->chunkCount = (prevChunk != NULL) ? (prevChunk->chunkCount + 1u) : 1u;
    if (prevChunk != NULL) {
        newChunk->compactAt = prevChunk->compactAt;
    } else {
        uint32_t nextCompactAt = compactTriggerChunks;
        if (UNLIKELY(!binDiagCounts.empty() && !binDiagCounts[bin].empty())) {
            const uint32_t diagChunks = (uint32_t)(binDiagCounts[bin].size() / chunkPayloadCapacity(chunkAlignmentMask));
            nextCompactAt = std::max(compactTriggerChunks, diagChunks * 2u);
        }
        newChunk->compactAt = nextCompactAt;
    }
    uint32_t *payload = chunkPayload(newChunk);
    payload[0] = packedEntry;
    bins[bin] = payload + 1;
}

inline __attribute__((always_inline)) void FastHighBitMatcher::storeEntry(
        uint32_t **binPtrs, unsigned int shift, uint32_t localIdMask, uintptr_t alignMask,
        uint32_t seqId, uint16_t position_j, uint32_t position_i) {
    const uint32_t diagonal = (position_i - (uint32_t)position_j) & 0xFFFFu;
    const uint32_t packedEntry = ((seqId & localIdMask) << 16) | diagonal;
    const size_t bin = seqId >> shift;
    uint32_t *binPtr = binPtrs[bin];
    if (UNLIKELY(((uintptr_t)binPtr & alignMask) == 0)) {
        allocateChunkAndStore(bin, packedEntry);
    } else {
        *binPtr++ = packedEntry;
        binPtrs[bin] = binPtr;
    }
}

void __attribute__((noinline)) FastHighBitMatcher::flushPendingEntries() {
    const size_t batchCount = pendingBatchCount;
    uint32_t **binPtrs = bins.data();
    const unsigned int shift = binShift;
    const uint32_t localIdMask = (uint32_t)(duplicateBitArraySize - 1u);
    const uintptr_t alignMask = chunkAlignmentMask;
    const size_t primeEnd = std::min<size_t>(batchCount, ENTRY_PREFETCH_DISTANCE);
    for (size_t p = 0; p < primeEnd; ++p) {
        prefetchIndexEntries(pendingBatches[p].entries, pendingBatches[p].entryCount);
    }
    const PendingEntryBatch *const batchEnd = pendingBatches + batchCount;
    for (const PendingEntryBatch *batch = pendingBatches; batch < batchEnd; ++batch) {
        if (LIKELY(batch + ENTRY_PREFETCH_DISTANCE < batchEnd)) {
            prefetchIndexEntries(batch[ENTRY_PREFETCH_DISTANCE].entries, batch[ENTRY_PREFETCH_DISTANCE].entryCount);
        }
        const uint32_t position_i = batch->position_i;
        const IndexEntryLocal * __restrict entry = batch->entries;
        size_t remaining = batch->entryCount;
        if (UNLIKELY(remaining > 64u)) {
            do {
                __builtin_prefetch(entry + 64u, 0, PREFETCH_LOCALITY);
                for (size_t k = 0; k < 10u; ++k, ++entry) {
                    storeEntry(binPtrs, shift, localIdMask, alignMask, entry->seqId, entry->position_j, position_i);
                }
                remaining -= 10u;
            } while (remaining > 64u);
        }
        do {
            storeEntry(binPtrs, shift, localIdMask, alignMask, entry->seqId, entry->position_j, position_i);
            ++entry;
        } while (--remaining != 0);
    }
    pendingBatchCount = 0;
}

static inline size_t emitDedup4Bin(
        uint32_t **dedupTable, size_t *dedupTableCap,
        unsigned int binBaseSeqId, const uint32_t * __restrict src, size_t elementCount,
        CounterResult * __restrict dst) {
    const uint32_t need = (uint32_t)(elementCount + (elementCount >> 1));
    const uint32_t log2Slots = 32u - (uint32_t)__builtin_clz(std::max<uint32_t>(need, 64u) - 1u);
    const uint32_t tableSlots = (uint32_t)1 << log2Slots;
    if (UNLIKELY(*dedupTableCap < tableSlots)) {
        free(*dedupTable);
        *dedupTableCap = tableSlots;
        *dedupTable = (uint32_t *)mem_align(64, (size_t)tableSlots * sizeof(uint32_t));
    }
    memset(*dedupTable, 0, (size_t)tableSlots * sizeof(uint32_t));
    const uint32_t log2Buckets = log2Slots - 2u;
    const uint32_t bucketMask = ((uint32_t)1 << log2Buckets) - 1u;
    const uint32_t hashShift = 32u - log2Buckets;
    uint32_t * __restrict ht = *dedupTable;
    size_t emitted = 0;
    for (size_t i = 0; i < elementCount; ++i) {
        const uint32_t e = src[i];
        const uint32_t emit = simdi32_dedup4_128(ht, bucketMask, hashShift, e);
        const CounterResult r = { binBaseSeqId | (e >> 16), (unsigned short)e, 0, 0 };
        memcpy(dst + emitted, &r, sizeof(CounterResult));
        emitted += emit;
    }
    return emitted;
}

size_t __attribute__((noinline)) FastHighBitMatcher::findDuplicates(
        CounterResult *&output, size_t &outputSize,
        size_t flushThreshold, FlushFn onFlush, void *flushCtx) {
    flushPendingEntries();
    uint64_t * __restrict dupBitArray = duplicateBitArray.data();
    const size_t payloadElements = chunkPayloadCapacity(chunkAlignmentMask);
    const size_t numBins = bins.size();
    const bool hasDiagCounts = !binDiagCounts.empty();
    size_t doubleCount = 0;
    size_t flushedEnd = 0;

    for (size_t bin = 0; bin < numBins; ++bin) {
        uint32_t *binPtr = bins[bin];
        const bool binHasCounts = hasDiagCounts && !binDiagCounts[bin].empty();
        if (binPtr == NULL && !binHasCounts) {
            continue;
        }
        const unsigned int binBaseSeqId = (unsigned int)(bin << binShift);
        if (binHasCounts) {
            if (binPtr != NULL) {
                compactBin(bin);
            }
            prepareOutputBin(output, outputSize, doubleCount, flushedEnd,
                             flushThreshold, onFlush, flushCtx, duplicateBitArraySize);
            const std::vector<DiagCount> &counts = binDiagCounts[bin];
            for (size_t i = 0, n = counts.size(); i < n; ) {
                const uint32_t localId = counts[i].entry >> 16;
                ScoreAccumulator acc = { 0, 0, 0 };
                for (; i < n && (counts[i].entry >> 16) == localId; ++i) {
                    accumulateDiagonal(&acc, (unsigned short)counts[i].entry, counts[i].count);
                }
                if (acc.totalScore > 0) {
                    output[doubleCount++] = { binBaseSeqId | localId, acc.bestDiagonal, acc.totalScore, 0 };
                }
            }
            std::vector<DiagCount>().swap(binDiagCounts[bin]);
            continue;
        }
        bins[bin] = NULL;

        FastHighBitChunk *tailChunk = chunkFromBinPtr(binPtr, chunkAlignmentMask);
        const size_t tailEntries = (size_t)(binPtr - chunkPayload(tailChunk));
        const size_t currBinSize = ((size_t)tailChunk->chunkCount - 1u) * payloadElements + tailEntries;

        // Pass 1: single-array 64-bit seen filter (128-512 KiB), compacting duplicate-or-diag0 triggers.
        ensureTmpBuf(&tmpElementBuffer, &tmpElementBufferSize, currBinSize);
        uint32_t * __restrict tmpBuf = tmpElementBuffer;
        const size_t hitCount = compactChunks<true>(tailChunk, tailEntries, payloadElements, dupBitArray, tmpBuf);
        if (currBinSize < (duplicateBitArraySize >> 4)) {
            size_t len = tailEntries;
            for (FastHighBitChunk *c = tailChunk; c != NULL; c = c->prev, len = payloadElements) {
                const uint32_t * __restrict p = chunkPayload(c);
                for (size_t n = 0; n < len; ++n) {
                    dupBitArray[p[n] >> 16] = 0;
                }
            }
        } else {
            memset(dupBitArray, 0, duplicateBitArraySize * sizeof(uint64_t));
        }
        if (hitCount == 0) {
            continue;
        }

        // Pass 1.5: reuse dupBitArray as 64-bit hitBits populated from the small trigger list.
        for (size_t i = 0; i < hitCount; ++i) {
            const uint32_t entry = tmpBuf[i];
            dupBitArray[entry >> 16] |= (1ULL << (entry & 63u));
        }

        // Pass 2: branchless compaction of candidate duplicates into tmpElementBuffer.
        const size_t elementCount = compactChunks<false>(tailChunk, tailEntries, payloadElements, dupBitArray, tmpBuf);
        if (elementCount < (duplicateBitArraySize >> 3)) {
            for (size_t i = 0; i < elementCount; ++i) {
                dupBitArray[tmpBuf[i] >> 16] = 0;
            }
        } else {
            memset(dupBitArray, 0, duplicateBitArraySize * sizeof(uint64_t));
        }

        // Pass 3: exact 16-bit diagonal verification.
        // Default (--diag-score 1) uses a 4-way SIMD L1D open-addressed table (bit 31 free when binShift <= 15);
        // --diag-score 0 or binShift == 16 falls back to grouped per-seqId emission.
        prepareOutputBin(output, outputSize, doubleCount, flushedEnd,
                         flushThreshold, onFlush, flushCtx, elementCount);
        if (!computeTotalScore && binShift <= 15u && elementCount <= ((size_t)1 << 24)) {
            doubleCount += emitDedup4Bin(&dedupTable, &dedupTableCap, binBaseSeqId,
                                         tmpBuf, elementCount, output + doubleCount);
        } else {
            doubleCount += emitGroupedBin(binBaseSeqId, elementCount, output + doubleCount);
        }
    }

    binDiagCounts.clear();
    freeChunkHead = NULL;
    releaseSlabs(slabs, maxRetainedPoolSlabs, false);
    currentSlabOffset = slabs.empty() ? SLAB_BYTES : 0;
    trimBuffer(&tmpElementBuffer, &tmpElementBufferSize, (size_t)1 << 23);
    trimBuffer(&dedupTable, &dedupTableCap, (size_t)1 << 18);

    if (onFlush != NULL && doubleCount > flushedEnd) {
        doubleCount = onFlush(flushCtx, flushedEnd, doubleCount);
    }
    return doubleCount;
}
