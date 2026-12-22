#ifndef MMSEQS_FASTHIGHBITMATCHER_H
#define MMSEQS_FASTHIGHBITMATCHER_H

#include "IndexTable.h"
#include <cstdint>
#include <vector>

struct alignas(8) CounterResult {
    // split-local id (< 2^32 by construction; reconstructed to the global key via + dbFrom).
    unsigned int id;
    unsigned short diagonal;
    unsigned char count;
    unsigned char auxCount; // scratch slot for auxiliary (e.g. Foldseek 3Di) diagonal score

    static bool sortScore(const CounterResult &first, const CounterResult &second) {
        return first.count > second.count;
    }
};

struct FastHighBitChunk;

// Cache-friendly high-bit bucketed 2-hit diagonal matcher replacing CacheFriendlyOperations.
// Each thread owns one FastHighBitMatcher; active instances share an internal slab pool.
// Requires seqId < dbSize <= 2^32.
class FastHighBitMatcher {
public:
    typedef size_t (*FlushFn)(void *ctx, size_t startIdx, size_t endIdx);

    explicit FastHighBitMatcher(size_t dbSize, bool computeTotalScore = false);
    ~FastHighBitMatcher();
    FastHighBitMatcher(const FastHighBitMatcher &) = delete;
    FastHighBitMatcher &operator=(const FastHighBitMatcher &) = delete;

    // Buffer a non-empty posting list (`entryCount > 0`) for query position `position_i`;
    // entries are hashed into bins in batches so prefetching hides DRAM latency.
    inline void hashIndexEntry(unsigned short position_i, const IndexEntryLocal *inputArray, size_t entryCount) {
        pendingBatches[pendingBatchCount++] = { inputArray, entryCount, position_i };
        if (UNLIKELY(pendingBatchCount == PENDING_BATCH_CAP)) {
            flushPendingEntries();
        }
    }

    // Detect diagonal duplicates across all bins, writing CounterResults in non-decreasing
    // bin order (`id >> getBinShift()`). When `computeTotalScore` is true, each seqId appears
    // at most once with its total diagonal score. When `onFlush` is non-NULL, completed bins
    // are collapsed via `onFlush` whenever buffered output would exceed `flushThreshold`
    // (and once more on the final tail), preventing overflow while keeping hits <= dbSize.
    size_t findDuplicates(CounterResult *&output, size_t &outputSize,
                          size_t flushThreshold = SIZE_MAX, FlushFn onFlush = NULL, void *flushCtx = NULL);
    unsigned int getBinShift() const { return binShift; }

private:
    struct DiagCount {
        uint32_t entry; // (localId << 16) | diagonal
        uint32_t count; // exact total raw hit count across compactions
    };
    struct PendingEntryBatch {
        const IndexEntryLocal *entries;
        size_t entryCount;
        uint32_t position_i;
    };

    inline void storeEntry(uint32_t **binPtrs, unsigned int shift, uint32_t localIdMask, uintptr_t alignMask,
                           uint32_t seqId, uint16_t position_j, uint32_t position_i);
    void allocateChunkAndStore(size_t bin, uint32_t packedEntry);
    void compactBin(size_t bin);
    size_t emitGroupedBin(unsigned int binBaseSeqId, size_t elementCount, CounterResult * __restrict dst);
    void flushPendingEntries();

    unsigned int binShift;
    // Per-bin local ID span; duplicateBitArray[0..duplicateBitArraySize-1] fits in L1/L2 cache
    size_t duplicateBitArraySize;
    uintptr_t chunkAlignmentMask;
    uint32_t compactTriggerChunks;
    size_t maxRetainedPoolSlabs;
    bool computeTotalScore;

    enum { PENDING_BATCH_CAP = 1024 };

    // Current write pointer into each bin's active chunk (NULL if bin is empty)
    std::vector<uint32_t *> bins;
    // Exact sorted (entry, count) runs for compacted bins when computeTotalScore is true
    std::vector<std::vector<DiagCount>> binDiagCounts;
    FastHighBitChunk *freeChunkHead = NULL;

    std::vector<unsigned char *> slabs;
    size_t currentSlabOffset;

    std::vector<uint64_t> duplicateBitArray;
    std::vector<uint16_t> activeLocalIds;
    uint32_t *tmpElementBuffer = NULL;
    size_t tmpElementBufferSize = 0;
    uint32_t *dedupTable = NULL;
    size_t dedupTableCap = 0;

    size_t pendingBatchCount = 0;
    PendingEntryBatch pendingBatches[PENDING_BATCH_CAP];
};

#endif
