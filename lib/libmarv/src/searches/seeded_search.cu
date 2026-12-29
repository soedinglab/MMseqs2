#include "seeded_search.cuh"
#include "seeded_search_core.cuh"

#include "../cuda_hip_rename.h"

#if defined(__HIPCC__)
    #include "hip/hip_runtime.h"
    #include <hipcub/hipcub.hpp>
    namespace cub = hipcub;
#else
    #include <cub/cub.cuh>
#endif

#include <utility>
#include "../cuda_errorcheck.cuh"
#include "../hpc_helpers/cuda_raiiwrappers.cuh"

#include <algorithm>
#include <cstring>
#include <exception>
#include <memory>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>
#if defined(_OPENMP)
    #include <omp.h>
#endif

#include "../namespace.hpp"
LIBMARV_NAMESPACE_BEGIN

// Named detail namespace (not anonymous) because NVCC forbids passing types with internal linkage
// (e.g., MaxInt32Op, ScanParams) as template arguments or parameters to __global__ kernels.
namespace seeded_detail {

using namespace libmarv_seeded_core;

constexpr int SCAN_BLOCK_THREADS = 256;
constexpr int GROUP_SIZE = 32;
constexpr int GROUPS_PER_BLOCK = SCAN_BLOCK_THREADS / GROUP_SIZE;
constexpr int TILE_WIDTH = GROUP_SIZE + MAX_SEED_SPAN - 1;
constexpr int TILE_STRIDE = TILE_WIDTH + 4; // 56 bytes, padded for clean shared-memory access
constexpr int DIAG_CACHE_SLOTS = 128;

constexpr int COUNTER_HIT_COUNT = 0;
constexpr int COUNTER_UNIQUE_COUNT = 1;
constexpr int NUM_DEVICE_COUNTERS = 2;

constexpr size_t MAX_TARGET_BATCH_GAP_BYTES = 1ull << 20; // Break batch if offsets jump by > 1 MiB
constexpr size_t MERGE_MINI_BATCH_QUERIES = 16384ull;

static_assert(sizeof(unsigned long long) == sizeof(uint64_t), "64-bit atomics require 64-bit unsigned long long");

struct ScopedDeviceGuard {
    int previousDevice = 0;
    bool hasDevice = false;

    ScopedDeviceGuard() noexcept {
        hasDevice = (cudaGetDevice(&previousDevice) == cudaSuccess);
    }
    ScopedDeviceGuard(const ScopedDeviceGuard&) = delete;
    ScopedDeviceGuard& operator=(const ScopedDeviceGuard&) = delete;

    ~ScopedDeviceGuard() noexcept {
        if (hasDevice) {
            cudaSetDevice(previousDevice);
        }
    }
};

struct MaxInt32Op {
    __host__ __device__
    int32_t operator()(int32_t lhs, int32_t rhs) const noexcept {
        return lhs > rhs ? lhs : rhs;
    }
};

struct ShapeTables {
    uint64_t* blooms[NUM_SHAPES];
    uint32_t* bucketOffsets[NUM_SHAPES];
    SeedEntry* seedEntries[NUM_SHAPES];
    uint32_t bloomWordMask;
};

struct ScanParams {
    const uint8_t* querySeqs;
    const int8_t* queryBiases;
    const uint32_t* queryOffsets;
    const int32_t* queryLengths;
    ShapeTables tables;
    const int32_t* queryMinTopScore;
    int xDrop;
    uint32_t hitQueueCapacity;
    uint32_t* hitCount;
    uint64_t* hitKeys;
    int32_t* hitScores;
};

template <typename T>
struct DeviceArray {
    int deviceId = 0;
    T* ptr = nullptr;
    size_t capacity = 0;

    DeviceArray() = default;
    DeviceArray(const DeviceArray&) = delete;
    DeviceArray& operator=(const DeviceArray&) = delete;

    void allocate(int targetDevice, size_t count) {
        free();
        if (count == 0) {
            return;
        }
        deviceId = targetDevice;
        CUDACHECK(cudaSetDevice(deviceId));
        void* rawPtr = nullptr;
        CUDACHECK(cudaMalloc(&rawPtr, count * sizeof(T)));
        ptr = static_cast<T*>(rawPtr);
        capacity = count;
    }

    void ensure(int targetDevice, size_t count) {
        if (count > capacity || targetDevice != deviceId) {
            allocate(targetDevice, count);
        }
    }

    void free() noexcept {
        if (ptr != nullptr) {
            ScopedDeviceGuard guard;
            cudaSetDevice(deviceId);
            cudaFree(ptr);
            ptr = nullptr;
            capacity = 0;
        }
    }

    ~DeviceArray() noexcept {
        free();
    }
};

template <typename T>
struct PinnedArray {
    T* ptr = nullptr;
    size_t capacity = 0;

    PinnedArray() = default;
    PinnedArray(const PinnedArray&) = delete;
    PinnedArray& operator=(const PinnedArray&) = delete;

    void allocate(size_t count) {
        free();
        if (count == 0) {
            return;
        }
        void* rawPtr = nullptr;
        CUDACHECK(cudaMallocHost(&rawPtr, count * sizeof(T)));
        ptr = static_cast<T*>(rawPtr);
        capacity = count;
    }

    void free() noexcept {
        if (ptr != nullptr) {
            cudaFreeHost(ptr);
            ptr = nullptr;
            capacity = 0;
        }
    }

    ~PinnedArray() noexcept {
        free();
    }
};

__device__ __forceinline__ void atomicOr64(uint64_t* address, uint64_t value) {
    atomicOr(reinterpret_cast<unsigned long long*>(address), static_cast<unsigned long long>(value));
}

__device__ __forceinline__ uint64_t atomicRead64Shared(uint64_t* address) {
    return static_cast<uint64_t>(atomicOr(reinterpret_cast<unsigned long long*>(address), 0ULL));
}

__device__ __forceinline__ void atomicStore64Shared(uint64_t* address, uint64_t value) {
    atomicExch(reinterpret_cast<unsigned long long*>(address), static_cast<unsigned long long>(value));
}

__device__ __forceinline__ void groupSyncBarrier() {
#if defined(__CUDA_ARCH__)
    __syncwarp();
#elif defined(__HIP_DEVICE_COMPILE__)
    #if defined(__has_builtin)
        #if __has_builtin(__builtin_amdgcn_wave_barrier)
            __builtin_amdgcn_wave_barrier();
        #else
            __threadfence_block();
        #endif
    #else
        __threadfence_block();
    #endif
#else
    __threadfence_block();
#endif
}

// Atomic update for per-warp shared diagonal cache: preserves the largest rightEndTargetPos on matching diagKey40.
__device__ __forceinline__ void atomicUpdateDiagCache(
    uint64_t* slotAddress,
    uint64_t initialCached,
    uint64_t diagKey40,
    uint32_t rightEndTargetPos
) {
    unsigned long long* rawSlot = reinterpret_cast<unsigned long long*>(slotAddress);
    const unsigned long long desired = static_cast<unsigned long long>(diagKey40 | static_cast<uint64_t>(rightEndTargetPos));
    unsigned long long observed = static_cast<unsigned long long>(initialCached);
    for (int attempt = 0; attempt < 2; ++attempt) {
        if ((observed & ~static_cast<unsigned long long>(DIAG_CACHE_POS_MASK)) == diagKey40
            && static_cast<uint32_t>(observed & DIAG_CACHE_POS_MASK) >= rightEndTargetPos) {
            return;
        }
        const unsigned long long previous = atomicCAS(rawSlot, observed, desired);
        if (previous == observed) {
            return;
        }
        observed = previous;
    }
}

template <typename T>
__device__ __forceinline__ T readOnlyLoad(const T* ptr) {
#if defined(__CUDA_ARCH__)
    return __ldg(ptr);
#else
    return *ptr;
#endif
}

// Strict-aliasing-safe single 64-bit read-only load of an 8-byte aligned SeedEntry (LDG.E.64 on CUDA, global_load_dwordx2 on HIP).
__device__ __forceinline__ SeedEntry readOnlyLoadSeedEntry(const SeedEntry* ptr) {
#if defined(__CUDA_ARCH__)
    const uint64_t packedEntry = static_cast<uint64_t>(__ldg(reinterpret_cast<const unsigned long long*>(ptr)));
    return unpackSeedEntry(packedEntry);
#else
    uint64_t packedEntry = 0;
    std::memcpy(&packedEntry, ptr, sizeof(packedEntry));
    return unpackSeedEntry(packedEntry);
#endif
}

__device__ __forceinline__ uint32_t warpAggregatedAtomicAdd(uint32_t* counter) {
#if defined(__CUDA_ARCH__)
    const uint32_t activeMask = __activemask();
    const int leaderLane = __ffs(static_cast<int>(activeMask)) - 1;
    const uint32_t activeCount = static_cast<uint32_t>(__popc(activeMask));
    const uint32_t laneMaskLt = (1u << (threadIdx.x & 31u)) - 1u;
    const uint32_t laneRank = static_cast<uint32_t>(__popc(activeMask & laneMaskLt));
    uint32_t baseOffset = 0;
    if (static_cast<int>(threadIdx.x & 31u) == leaderLane) {
        baseOffset = atomicAdd(counter, activeCount);
    }
    return __shfl_sync(activeMask, baseOffset, leaderLane) + laneRank;
#else
    return atomicAdd(counter, 1u);
#endif
}

// Pass 1 of query index build: count seeds per bucket and populate the 64-bit blocked Bloom filter.
template <int ShapeIdx>
__global__
void countQuerySeedsKernel(
    const uint8_t* __restrict__ d_querySeqs,
    const uint32_t* __restrict__ d_queryOffsets,
    const int32_t* __restrict__ d_queryLengths,
    uint32_t numQueries,
    const uint8_t* __restrict__ d_aaToReduced11,
    uint32_t bloomWordMask,
    uint64_t* __restrict__ d_bloom,
    uint32_t* __restrict__ d_bucketCounts
) {
    __shared__ uint8_t s_aaToReduced11[NUM_STANDARD_AA];
    if (threadIdx.x < NUM_STANDARD_AA) {
        s_aaToReduced11[threadIdx.x] = d_aaToReduced11[threadIdx.x];
    }
    __syncthreads();

    const uint32_t globalGroupId = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const uint32_t laneId = threadIdx.x & 31u;
    const uint32_t numGlobalGroups = (gridDim.x * blockDim.x) >> 5;
    constexpr int span = shapeSpan(ShapeIdx);

    for (uint32_t queryId = globalGroupId; queryId < numQueries; queryId += numGlobalGroups) {
        const int queryLen = d_queryLengths[queryId];
        if (queryLen < span) {
            continue;
        }
        // Clamp indexed positions to uint16_t max (65535); ungapped extension still traverses full queryLen.
        const int maxSeedPos = (queryLen - span < 65535) ? (queryLen - span) : 65535;
        const uint8_t* querySeq = d_querySeqs + d_queryOffsets[queryId];

        for (int pos = static_cast<int>(laneId); pos <= maxSeedPos; pos += GROUP_SIZE) {
            uint64_t permuted42 = 0;
            if (!extractSeedFromSequence<ShapeIdx>(querySeq, pos, s_aaToReduced11, permuted42)) {
                continue;
            }

            uint32_t wordIdx = 0;
            uint64_t bitMask = 0;
            bloomAddress64(permuted42, bloomWordMask, wordIdx, bitMask);
            atomicOr64(&d_bloom[wordIdx], bitMask);

            const uint32_t bucket = static_cast<uint32_t>(permuted42 & BUCKET_MASK);
            atomicAdd(&d_bucketCounts[bucket], 1u);
        }
    }
}

__global__
void clampBucketCountsKernel(uint32_t* __restrict__ d_bucketCounts, uint32_t numBuckets, uint32_t maxBucketCap) {
    const uint32_t bucketIdx = blockIdx.x * blockDim.x + threadIdx.x;
    if (bucketIdx < numBuckets && d_bucketCounts[bucketIdx] > maxBucketCap) {
        d_bucketCounts[bucketIdx] = maxBucketCap;
    }
}

// Pass 2 of query index build: scatter SeedEntry records directly into CSR buckets.
template <int ShapeIdx>
__global__
void fillQuerySeedsKernel(
    const uint8_t* __restrict__ d_querySeqs,
    const uint32_t* __restrict__ d_queryOffsets,
    const int32_t* __restrict__ d_queryLengths,
    uint32_t numQueries,
    const uint8_t* __restrict__ d_aaToReduced11,
    const uint32_t* __restrict__ d_bucketOffsets,
    uint32_t* __restrict__ d_bucketWriteCounts,
    SeedEntry* __restrict__ d_seedEntries
) {
    __shared__ uint8_t s_aaToReduced11[NUM_STANDARD_AA];
    if (threadIdx.x < NUM_STANDARD_AA) {
        s_aaToReduced11[threadIdx.x] = d_aaToReduced11[threadIdx.x];
    }
    __syncthreads();

    const uint32_t globalGroupId = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const uint32_t laneId = threadIdx.x & 31u;
    const uint32_t numGlobalGroups = (gridDim.x * blockDim.x) >> 5;
    constexpr int span = shapeSpan(ShapeIdx);

    for (uint32_t queryId = globalGroupId; queryId < numQueries; queryId += numGlobalGroups) {
        const int queryLen = d_queryLengths[queryId];
        if (queryLen < span) {
            continue;
        }
        const int maxSeedPos = (queryLen - span < 65535) ? (queryLen - span) : 65535;
        const uint8_t* querySeq = d_querySeqs + d_queryOffsets[queryId];

        for (int pos = static_cast<int>(laneId); pos <= maxSeedPos; pos += GROUP_SIZE) {
            uint64_t permuted42 = 0;
            if (!extractSeedFromSequence<ShapeIdx>(querySeq, pos, s_aaToReduced11, permuted42)) {
                continue;
            }

            const uint32_t bucket = static_cast<uint32_t>(permuted42 & BUCKET_MASK);
            const uint16_t tag = static_cast<uint16_t>(permuted42 >> BUCKET_BITS);
            const uint32_t bucketBegin = d_bucketOffsets[bucket];
            const uint32_t bucketCapacity = d_bucketOffsets[bucket + 1] - bucketBegin;
            if (bucketCapacity == 0) {
                continue;
            }

            const uint32_t localEntryIdx = atomicAdd(&d_bucketWriteCounts[bucket], 1u);
            if (localEntryIdx < bucketCapacity) {
                d_seedEntries[bucketBegin + localEntryIdx] = SeedEntry{queryId, static_cast<uint16_t>(pos), tag};
            }
        }
    }
}

__global__
void initQueryMinScoresKernel(int32_t* __restrict__ d_queryMinTopScore, uint32_t numQueries, int32_t minScore) {
    const uint32_t queryIdx = blockIdx.x * blockDim.x + threadIdx.x;
    if (queryIdx < numQueries) {
        d_queryMinTopScore[queryIdx] = minScore;
    }
}

// Slow path shared across all 4 shapes (__noinline__ prevents 4x register/I-cache bloat in scanTargetBatchKernel).
__device__ __noinline__ void probeBucketAndExtend(
    const uint32_t* __restrict__ bucketOffsets,
    const SeedEntry* __restrict__ seedEntries,
    uint64_t permuted42,
    int targetPos,
    const uint8_t* targetSeq,
    int targetLen,
    uint32_t targetGlobalId,
    const ScanParams& params,
    const int8_t* s_subMat,
    uint64_t* groupDiagCache
) {
    const uint32_t bucket = static_cast<uint32_t>(permuted42 & BUCKET_MASK);
    const uint16_t tag = static_cast<uint16_t>(permuted42 >> BUCKET_BITS);
    const uint32_t bucketBegin = readOnlyLoad(&bucketOffsets[bucket]);
    const uint32_t bucketEnd = readOnlyLoad(&bucketOffsets[bucket + 1]);

    for (uint32_t entryIdx = bucketBegin; entryIdx < bucketEnd; ++entryIdx) {
        // Single 64-bit read-only load unpacked into (queryId, queryPos, tag) without strict-aliasing UB.
        const SeedEntry entry = readOnlyLoadSeedEntry(&seedEntries[entryIdx]);
        if (entry.tag != tag) {
            continue;
        }

        const uint32_t queryId = entry.queryId;
        const int queryPos = static_cast<int>(entry.queryPos);
        const int32_t diagonal = targetPos - queryPos;
        const uint64_t diagKey40 = hashDiagonalKey40(queryId, diagonal);
        const uint32_t cacheSlot = static_cast<uint32_t>(diagKey40 >> 24) & (DIAG_CACHE_SLOTS - 1u);

        // Race-free check: skip redundant extension if (queryId, diagonal) already extended past targetPos.
        const uint64_t cached = atomicRead64Shared(&groupDiagCache[cacheSlot]);
        if ((cached & ~static_cast<uint64_t>(DIAG_CACHE_POS_MASK)) == diagKey40
            && static_cast<uint32_t>(targetPos) <= static_cast<uint32_t>(cached & DIAG_CACHE_POS_MASK)) {
            continue;
        }

        const int queryLen = readOnlyLoad(&params.queryLengths[queryId]);
        const uint32_t queryOffset = readOnlyLoad(&params.queryOffsets[queryId]);
        const uint8_t* querySeq = params.querySeqs + queryOffset;
        const int8_t* queryBias = params.queryBiases ? (params.queryBiases + queryOffset) : nullptr;

        int rightEndTargetPos = targetPos;
        const int score = extendSeedUngapped(
            querySeq, queryBias, queryLen, queryPos,
            targetSeq, targetLen, targetPos,
            s_subMat, params.xDrop, rightEndTargetPos
        );

        if (rightEndTargetPos >= 0 && static_cast<uint32_t>(rightEndTargetPos) <= DIAG_CACHE_POS_MASK) {
            atomicUpdateDiagCache(
                &groupDiagCache[cacheSlot], cached, diagKey40, static_cast<uint32_t>(rightEndTargetPos)
            );
        }

        if (score > readOnlyLoad(&params.queryMinTopScore[queryId])) {
            const uint32_t outIdx = warpAggregatedAtomicAdd(params.hitCount);
            if (outIdx < params.hitQueueCapacity) {
                params.hitKeys[outIdx] = (static_cast<uint64_t>(queryId) << 32) | static_cast<uint64_t>(targetGlobalId);
                params.hitScores[outIdx] = score;
            }
        }
    }
}

// 2-phase pipelined multi-shape Bloom probe:
// Phase 1 issues all valid 64-bit Bloom loads back-to-back with zero function calls (up to 4x DRAM MLP).
// Phase 2 tests the 4-bit hit mask (>99.5% of positions return immediately) and extends only hit shapes.
__device__ __forceinline__ void probeAllShapes(
    const uint8_t* reducedWindow,
    int targetPos,
    const uint8_t* targetSeq,
    int targetLen,
    uint32_t targetGlobalId,
    const ScanParams& params,
    const int8_t* s_subMat,
    uint64_t* groupDiagCache
) {
    // Caller guarantees targetPos + MIN_SEED_SPAN <= targetLen, so reducedWindow[0..14] are valid.
    // All 4 shapes require valid residues at offsets 0 and 1; shapes 0..2 also require offset 2.
    if (reducedWindow[0] == INVALID_REDUCED_CLASS || reducedWindow[1] == INVALID_REDUCED_CLASS) {
        return;
    }

    uint64_t permuted42[NUM_SHAPES] = {0ULL, 0ULL, 0ULL, 0ULL};
    uint32_t wordIdx[NUM_SHAPES] = {0u, 0u, 0u, 0u};
    uint64_t bitMask[NUM_SHAPES] = {0ULL, 0ULL, 0ULL, 0ULL};
    bool valid[NUM_SHAPES] = {false, false, false, false};

    const uint32_t bloomWordMask = params.tables.bloomWordMask;
    if (reducedWindow[2] != INVALID_REDUCED_CLASS) {
        valid[0] = prepareShapeBloomProbe<0>(
            reducedWindow, targetPos, targetLen, bloomWordMask, permuted42[0], wordIdx[0], bitMask[0]
        );
        valid[1] = prepareShapeBloomProbe<1>(
            reducedWindow, targetPos, targetLen, bloomWordMask, permuted42[1], wordIdx[1], bitMask[1]
        );
        valid[2] = prepareShapeBloomProbe<2>(
            reducedWindow, targetPos, targetLen, bloomWordMask, permuted42[2], wordIdx[2], bitMask[2]
        );
    }
    valid[3] = prepareShapeBloomProbe<3>(
        reducedWindow, targetPos, targetLen, bloomWordMask, permuted42[3], wordIdx[3], bitMask[3]
    );

    // Issue all valid random 64-bit Bloom loads back-to-back without ABI barriers so all LDG.E.64 overlap.
    const uint64_t bloomWords[NUM_SHAPES] = {
        valid[0] ? readOnlyLoad(&params.tables.blooms[0][wordIdx[0]]) : 0ULL,
        valid[1] ? readOnlyLoad(&params.tables.blooms[1][wordIdx[1]]) : 0ULL,
        valid[2] ? readOnlyLoad(&params.tables.blooms[2][wordIdx[2]]) : 0ULL,
        valid[3] ? readOnlyLoad(&params.tables.blooms[3][wordIdx[3]]) : 0ULL
    };

    const uint32_t hitMask = computeBloomHitMask(valid, bloomWords, bitMask);
    if (hitMask == 0u) {
        return;
    }

#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
    #pragma unroll
#endif
    for (int shapeIdx = 0; shapeIdx < NUM_SHAPES; ++shapeIdx) {
        if ((hitMask & (1u << shapeIdx)) != 0u) {
            probeBucketAndExtend(
                params.tables.bucketOffsets[shapeIdx],
                params.tables.seedEntries[shapeIdx],
                permuted42[shapeIdx],
                targetPos, targetSeq, targetLen, targetGlobalId,
                params, s_subMat, groupDiagCache
            );
        }
    }
}

// Scan a target sub-batch against all 4 spaced-seed tables, extending hits on the fly in registers.
__global__
__launch_bounds__(SCAN_BLOCK_THREADS, 4)
void scanTargetBatchKernel(
    const char* __restrict__ d_targetChars,
    const uint32_t* __restrict__ d_targetOffsets,
    const int32_t* __restrict__ d_targetLengths,
    uint32_t subBatchOffset,
    uint32_t subBatchCount,
    uint32_t batchTargetBaseId,
    const int8_t* __restrict__ d_subMat21x21,
    const uint8_t* __restrict__ d_aaToReduced11,
    ScanParams params
) {
    __shared__ int8_t s_subMat[441];
    __shared__ uint8_t s_aaToReduced11[NUM_STANDARD_AA];
    __shared__ uint64_t s_diagCache[GROUPS_PER_BLOCK][DIAG_CACHE_SLOTS];
#if defined(__CUDA_ARCH__)
    __shared__ uint8_t s_reducedTile[GROUPS_PER_BLOCK][TILE_STRIDE];
#endif

    for (int matIdx = static_cast<int>(threadIdx.x); matIdx < 441; matIdx += static_cast<int>(blockDim.x)) {
        s_subMat[matIdx] = d_subMat21x21[matIdx];
    }
    if (threadIdx.x < NUM_STANDARD_AA) {
        s_aaToReduced11[threadIdx.x] = d_aaToReduced11[threadIdx.x];
    }
    __syncthreads();

    const uint32_t groupInBlock = threadIdx.x >> 5;
    const uint32_t laneId = threadIdx.x & 31u;
    const uint32_t globalGroupId = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const uint32_t numGlobalGroups = (gridDim.x * blockDim.x) >> 5;
    uint64_t* groupDiagCache = s_diagCache[groupInBlock];

    for (uint32_t localIdx = globalGroupId; localIdx < subBatchCount; localIdx += numGlobalGroups) {
        const uint32_t targetLocalId = subBatchOffset + localIdx;
        const int targetLen = d_targetLengths[targetLocalId];
        if (targetLen < MIN_SEED_SPAN) {
            continue;
        }

        const uint32_t targetGlobalId = batchTargetBaseId + targetLocalId;
        const uint8_t* targetSeq = reinterpret_cast<const uint8_t*>(d_targetChars + d_targetOffsets[targetLocalId]);

        // Clear the per-group diagonal deduplication cache atomically so clears never race with atomic reads.
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
        #pragma unroll
#endif
        for (int slotIdx = static_cast<int>(laneId); slotIdx < DIAG_CACHE_SLOTS; slotIdx += GROUP_SIZE) {
            atomicStore64Shared(&groupDiagCache[slotIdx], UINT64_MAX);
        }
        groupSyncBarrier();

        // Uniform loop bound across all 32 lanes of the group so warp-level tile syncs are deadlock-free.
        for (int basePos = 0; basePos + MIN_SEED_SPAN <= targetLen; basePos += GROUP_SIZE) {
            const int targetPos = basePos + static_cast<int>(laneId);
#if defined(__CUDA_ARCH__)
            const int tileValidLen = (targetLen - basePos < TILE_WIDTH) ? (targetLen - basePos) : TILE_WIDTH;
            if (static_cast<int>(laneId) < tileValidLen) {
                s_reducedTile[groupInBlock][laneId] =
                    aminoAcidToReduced11(targetSeq[basePos + static_cast<int>(laneId)], s_aaToReduced11);
            }
            const int secondTileIdx = static_cast<int>(laneId) + GROUP_SIZE;
            if (secondTileIdx < tileValidLen) {
                s_reducedTile[groupInBlock][secondTileIdx] =
                    aminoAcidToReduced11(targetSeq[basePos + secondTileIdx], s_aaToReduced11);
            }
            __syncwarp();

            if (targetPos + MIN_SEED_SPAN <= targetLen) {
                probeAllShapes(
                    s_reducedTile[groupInBlock] + laneId,
                    targetPos, targetSeq, targetLen, targetGlobalId,
                    params, s_subMat, groupDiagCache
                );
            }
            // Prevent fast lanes from overwriting s_reducedTile on the next basePos before slow lanes finish.
            __syncwarp();
#else
            if (targetPos + MIN_SEED_SPAN <= targetLen) {
                const int windowLen = (targetLen - targetPos < MAX_SEED_SPAN) ? (targetLen - targetPos) : MAX_SEED_SPAN;
                uint8_t reducedWindow[MAX_SEED_SPAN];
                for (int windowOffset = 0; windowOffset < windowLen; ++windowOffset) {
                    reducedWindow[windowOffset] = aminoAcidToReduced11(targetSeq[targetPos + windowOffset], s_aaToReduced11);
                }
                probeAllShapes(
                    reducedWindow,
                    targetPos, targetSeq, targetLen, targetGlobalId,
                    params, s_subMat, groupDiagCache
                );
            }
#endif
        }
#if !defined(__CUDA_ARCH__)
        // Ensure all lanes finish probing this target before any lane clears groupDiagCache for the next target.
        groupSyncBarrier();
#endif
    }
}

// Locate [start, end) run bounds per query in the sorted unique (queryId << 32 | targetId) array.
__global__
void findQueryRunBoundsKernel(
    const uint64_t* __restrict__ d_uniqueKeys,
    uint32_t numUnique,
    uint32_t* __restrict__ d_queryRunStart,
    uint32_t* __restrict__ d_queryRunEnd
) {
    const uint32_t idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= numUnique) {
        return;
    }

    const uint32_t queryIdx = static_cast<uint32_t>(d_uniqueKeys[idx] >> 32);
    if (idx == 0 || static_cast<uint32_t>(d_uniqueKeys[idx - 1] >> 32) != queryIdx) {
        d_queryRunStart[queryIdx] = idx;
    }
    if (idx + 1 == numUnique || static_cast<uint32_t>(d_uniqueKeys[idx + 1] >> 32) != queryIdx) {
        d_queryRunEnd[queryIdx] = idx + 1;
    }
}

// Merge deduplicated hits into each query's binary min-heap and tighten d_queryMinTopScore.
__global__
void mergeTopNKernel(
    uint32_t numQueries,
    uint32_t topN,
    const uint32_t* __restrict__ d_queryRunStart,
    const uint32_t* __restrict__ d_queryRunEnd,
    const uint64_t* __restrict__ d_uniqueKeys,
    const int32_t* __restrict__ d_uniqueScores,
    int32_t* __restrict__ d_topScores,
    uint32_t* __restrict__ d_topIds,
    uint32_t* __restrict__ d_topCounts,
    int32_t* __restrict__ d_queryMinTopScore
) {
    const uint32_t queryIdx = blockIdx.x * blockDim.x + threadIdx.x;
    if (queryIdx >= numQueries) {
        return;
    }

    const uint32_t runBegin = d_queryRunStart[queryIdx];
    const uint32_t runEnd = d_queryRunEnd[queryIdx];
    if (runBegin >= runEnd) {
        return;
    }

    int32_t* heapScores = d_topScores + static_cast<size_t>(queryIdx) * topN;
    uint32_t* heapIds = d_topIds + static_cast<size_t>(queryIdx) * topN;
    uint32_t heapCount = d_topCounts[queryIdx];
    int32_t currentMinScore = d_queryMinTopScore[queryIdx];

    for (uint32_t idx = runBegin; idx < runEnd; ++idx) {
        const int32_t score = d_uniqueScores[idx];
        if (score <= currentMinScore) {
            continue;
        }
        const uint32_t targetId = static_cast<uint32_t>(d_uniqueKeys[idx] & 0xFFFFFFFFULL);
        minHeapInsert(heapScores, heapIds, heapCount, topN, score, targetId);
        if (heapCount == topN && heapScores[0] > currentMinScore) {
            currentMinScore = heapScores[0];
        }
    }

    d_topCounts[queryIdx] = heapCount;
    if (heapCount == topN && heapScores[0] > d_queryMinTopScore[queryIdx]) {
        d_queryMinTopScore[queryIdx] = heapScores[0];
    }
}

template <typename Fn>
void dispatchShape(int shapeIdx, Fn&& fn) {
    switch (shapeIdx) {
        case 0: fn(std::integral_constant<int, 0>{}); break;
        case 1: fn(std::integral_constant<int, 1>{}); break;
        case 2: fn(std::integral_constant<int, 2>{}); break;
        default: fn(std::integral_constant<int, 3>{}); break;
    }
}

void launchCountQuerySeeds(
    int shapeIdx,
    int numBlocks,
    cudaStream_t stream,
    const uint8_t* d_querySeqs,
    const uint32_t* d_queryOffsets,
    const int32_t* d_queryLengths,
    uint32_t numQueries,
    const uint8_t* d_aaToReduced11,
    uint32_t bloomWordMask,
    uint64_t* d_bloom,
    uint32_t* d_bucketCounts
) {
    dispatchShape(shapeIdx, [&](auto shapeTag) {
        static_cast<void>(shapeTag);
        constexpr int ShapeIdx = decltype(shapeTag)::value;
        countQuerySeedsKernel<ShapeIdx><<<numBlocks, SCAN_BLOCK_THREADS, 0, stream>>>(
            d_querySeqs, d_queryOffsets, d_queryLengths, numQueries,
            d_aaToReduced11, bloomWordMask, d_bloom, d_bucketCounts
        );
    });
    CUDACHECKASYNC;
}

void launchFillQuerySeeds(
    int shapeIdx,
    int numBlocks,
    cudaStream_t stream,
    const uint8_t* d_querySeqs,
    const uint32_t* d_queryOffsets,
    const int32_t* d_queryLengths,
    uint32_t numQueries,
    const uint8_t* d_aaToReduced11,
    const uint32_t* d_bucketOffsets,
    uint32_t* d_bucketWriteCounts,
    SeedEntry* d_seedEntries
) {
    dispatchShape(shapeIdx, [&](auto shapeTag) {
        static_cast<void>(shapeTag);
        constexpr int ShapeIdx = decltype(shapeTag)::value;
        fillQuerySeedsKernel<ShapeIdx><<<numBlocks, SCAN_BLOCK_THREADS, 0, stream>>>(
            d_querySeqs, d_queryOffsets, d_queryLengths, numQueries,
            d_aaToReduced11, d_bucketOffsets, d_bucketWriteCounts, d_seedEntries
        );
    });
    CUDACHECKASYNC;
}

struct TargetBatchSpan {
    size_t seqBegin = 0;
    size_t seqCount = 0;
    size_t charBase = 0;
    size_t charBytes = 0;
};

[[nodiscard]] std::vector<TargetBatchSpan> buildTargetBatches(
    const size_t* targetOffsets,
    const int32_t* targetLengths,
    size_t seqRangeBegin,
    size_t seqRangeEnd,
    size_t targetDataBytes,
    size_t maxBatchBytes,
    size_t maxBatchSeqs
) {
    std::vector<TargetBatchSpan> batches;
    size_t seqPos = seqRangeBegin;
    while (seqPos < seqRangeEnd) {
        const size_t charBase = targetOffsets[seqPos];
        size_t seqEnd = seqPos;
        size_t charEnd = charBase;
        while (seqEnd < seqRangeEnd && (seqEnd - seqPos) < maxBatchSeqs) {
            const size_t seqOffset = targetOffsets[seqEnd];
            const size_t seqLen = static_cast<size_t>(std::max<int32_t>(0, targetLengths[seqEnd]));
            if (seqEnd > seqPos) {
                // Guard against non-monotonic offsets or large dead gaps between entries.
                if (seqOffset < charBase || (seqOffset > charEnd && (seqOffset - charEnd) > MAX_TARGET_BATCH_GAP_BYTES)) {
                    break;
                }
            }
            const size_t seqEndByte = seqOffset + seqLen;
            const size_t nextCharEnd = std::max(charEnd, seqEndByte);
            if (seqEnd > seqPos && (nextCharEnd - charBase) > maxBatchBytes) {
                break;
            }
            charEnd = nextCharEnd;
            ++seqEnd;
        }
        charEnd = std::min(charEnd, targetDataBytes);
        TargetBatchSpan span;
        span.seqBegin = seqPos;
        span.seqCount = seqEnd - seqPos;
        span.charBase = charBase;
        span.charBytes = (charEnd > charBase) ? (charEnd - charBase) : 0;
        batches.push_back(span);
        seqPos = seqEnd;
    }
    return batches;
}

[[nodiscard]] uint32_t selectBloomWords64(size_t minFreeMemBytes, size_t totalQueryChars) noexcept {
    // Cap per-shape 64-bit Bloom size by available VRAM so fixed tables leave ample room for query indices.
    uint32_t maxWordsForVram = 1u << 24; // 128 MB per shape (512 MB total)
    if (minFreeMemBytes >= (32ull << 30)) {
        maxWordsForVram = 1u << 27;      // 1024 MB per shape (4.0 GB total -> ~0.04% FP at 400M seeds)
    } else if (minFreeMemBytes >= (16ull << 30)) {
        maxWordsForVram = 1u << 26;      // 512 MB per shape (2.0 GB total -> ~0.10% FP at 250M seeds)
    } else if (minFreeMemBytes >= (8ull << 30)) {
        maxWordsForVram = 1u << 25;      // 256 MB per shape (1.0 GB total)
    }

    // Target >= 16 bits per query residue (~20% fill with k=5 -> ~0.03% FP), rounded up to power of two.
    const size_t desiredWords = std::max<size_t>(1ull << 20, totalQueryChars / 4ull);
    uint32_t chosenWords = 1u << 20; // 8 MB per shape minimum
    while (chosenWords < maxWordsForVram && static_cast<size_t>(chosenWords) < desiredWords) {
        chosenWords <<= 1;
    }
    return chosenWords;
}

struct GpuSeededContext {
    int deviceId = 0;
    int numSMs = 0;
    uint32_t bloomWords64 = 0;
    uint32_t hitQueueCapacity = 0;
    size_t maxBatchBytes = 0;
    size_t maxBatchSeqs = 0;

    // Streams and events are emplaced only after cudaSetDevice(deviceId) to avoid wrong-device construction.
    std::optional<CudaStream> copyStream;
    std::optional<CudaStream> computeStream;
    std::optional<CudaEvent> copyDoneEvent[2];
    std::optional<CudaEvent> computeDoneEvent[2];

    // Fixed-size device tables
    DeviceArray<int8_t> d_subMat;
    DeviceArray<uint8_t> d_aaToReduced11;
    DeviceArray<uint64_t> d_blooms[NUM_SHAPES];
    DeviceArray<uint32_t> d_bucketCounts;
    DeviceArray<uint32_t> d_bucketOffsets[NUM_SHAPES];
    DeviceArray<SeedEntry> d_seedEntries[NUM_SHAPES];

    // Double-buffered target streaming
    PinnedArray<char> h_targetChars[2];
    PinnedArray<int32_t> h_targetLengths[2];
    PinnedArray<uint32_t> h_targetOffsets[2];
    DeviceArray<char> d_targetChars[2];
    DeviceArray<int32_t> d_targetLengths[2];
    DeviceArray<uint32_t> d_targetOffsets[2];

    // Hit queue + CUB sort/reduce buffers
    DeviceArray<uint32_t> d_hitCount;
    DeviceArray<uint32_t> d_numUnique;
    PinnedArray<uint32_t> h_deviceCounters;
    DeviceArray<uint64_t> d_hitKeys;
    DeviceArray<int32_t> d_hitScores;
    DeviceArray<uint64_t> d_sortedKeys;
    DeviceArray<int32_t> d_sortedScores;
    DeviceArray<char> d_cubTempStorage;

    // Query chunk buffers (resized per chunk as needed)
    DeviceArray<uint8_t> d_querySeqs;
    DeviceArray<int8_t> d_queryBiases;
    DeviceArray<uint32_t> d_queryOffsets;
    DeviceArray<int32_t> d_queryLengths;
    DeviceArray<uint32_t> d_queryRunStart;
    DeviceArray<uint32_t> d_queryRunEnd;
    DeviceArray<int32_t> d_topScores;
    DeviceArray<uint32_t> d_topIds;
    DeviceArray<uint32_t> d_topCounts;
    DeviceArray<int32_t> d_queryMinTopScore;

    // Host output buffers for one query chunk
    std::vector<int32_t> h_topScores;
    std::vector<uint32_t> h_topIds;
    std::vector<uint32_t> h_topCounts;

    ~GpuSeededContext() noexcept {
        // Quiesce in-flight async DMA/compute before member destructors free device/pinned buffers (exception safety).
        if (copyStream.has_value() || computeStream.has_value()) {
            ScopedDeviceGuard guard;
            if (cudaSetDevice(deviceId) == cudaSuccess) {
                if (copyStream.has_value()) {
                    cudaStreamSynchronize(copyStream->getStream());
                }
                if (computeStream.has_value()) {
                    cudaStreamSynchronize(computeStream->getStream());
                }
            }
        }
    }

    void init(
        int targetDevice,
        uint32_t bloomWords64_,
        uint32_t hitQueueCapacity_,
        size_t maxBatchBytes_,
        size_t maxBatchSeqs_,
        const int8_t subMat21x21[441],
        const uint8_t aaToReduced11[NUM_STANDARD_AA]
    ) {
        deviceId = targetDevice;
        bloomWords64 = bloomWords64_;
        hitQueueCapacity = hitQueueCapacity_;
        maxBatchBytes = maxBatchBytes_;
        maxBatchSeqs = maxBatchSeqs_;

        CUDACHECK(cudaSetDevice(deviceId));
        CUDACHECK(cudaDeviceGetAttribute(&numSMs, cudaDevAttrMultiProcessorCount, deviceId));

        copyStream.emplace(cudaStreamNonBlocking);
        computeStream.emplace(cudaStreamNonBlocking);
        const cudaStream_t copyStreamHandle = copyStream->getStream();
        const cudaStream_t computeStreamHandle = computeStream->getStream();
        for (int slotIdx = 0; slotIdx < 2; ++slotIdx) {
            copyDoneEvent[slotIdx].emplace(cudaEventDisableTiming);
            computeDoneEvent[slotIdx].emplace(cudaEventDisableTiming);
            CUDACHECK(cudaEventRecord(copyDoneEvent[slotIdx]->getEvent(), copyStreamHandle));
            CUDACHECK(cudaEventRecord(computeDoneEvent[slotIdx]->getEvent(), computeStreamHandle));
        }

        d_subMat.allocate(deviceId, 441);
        CUDACHECK(cudaMemcpyAsync(d_subMat.ptr, subMat21x21, 441 * sizeof(int8_t), cudaMemcpyHostToDevice, computeStreamHandle));

        d_aaToReduced11.allocate(deviceId, NUM_STANDARD_AA);
        CUDACHECK(cudaMemcpyAsync(
            d_aaToReduced11.ptr, aaToReduced11, NUM_STANDARD_AA * sizeof(uint8_t), cudaMemcpyHostToDevice, computeStreamHandle
        ));

        d_bucketCounts.allocate(deviceId, static_cast<size_t>(NUM_BUCKETS) + 1);
        for (int shapeIdx = 0; shapeIdx < NUM_SHAPES; ++shapeIdx) {
            d_blooms[shapeIdx].allocate(deviceId, bloomWords64);
            d_bucketOffsets[shapeIdx].allocate(deviceId, static_cast<size_t>(NUM_BUCKETS) + 1);
        }

        for (int slotIdx = 0; slotIdx < 2; ++slotIdx) {
            h_targetChars[slotIdx].allocate(maxBatchBytes);
            h_targetLengths[slotIdx].allocate(maxBatchSeqs);
            h_targetOffsets[slotIdx].allocate(maxBatchSeqs);
            d_targetChars[slotIdx].allocate(deviceId, maxBatchBytes);
            d_targetLengths[slotIdx].allocate(deviceId, maxBatchSeqs);
            d_targetOffsets[slotIdx].allocate(deviceId, maxBatchSeqs);
        }

        d_hitCount.allocate(deviceId, 1);
        d_numUnique.allocate(deviceId, 1);
        h_deviceCounters.allocate(NUM_DEVICE_COUNTERS);
        d_hitKeys.allocate(deviceId, hitQueueCapacity);
        d_hitScores.allocate(deviceId, hitQueueCapacity);
        d_sortedKeys.allocate(deviceId, hitQueueCapacity);
        d_sortedScores.allocate(deviceId, hitQueueCapacity);

        // Pre-query CUB temp storage size for Scan, SortPairs, and ReduceByKey.
        size_t scanBytes = 0;
        CUDACHECK(cub::DeviceScan::ExclusiveSum(
            nullptr, scanBytes, d_bucketCounts.ptr, d_bucketOffsets[0].ptr, static_cast<int>(NUM_BUCKETS + 1), computeStreamHandle
        ));
        size_t sortBytes = 0;
        CUDACHECK(cub::DeviceRadixSort::SortPairs(
            nullptr, sortBytes, d_hitKeys.ptr, d_sortedKeys.ptr, d_hitScores.ptr, d_sortedScores.ptr,
            static_cast<int>(hitQueueCapacity), 0, 64, computeStreamHandle
        ));
        size_t reduceBytes = 0;
        CUDACHECK(cub::DeviceReduce::ReduceByKey(
            nullptr, reduceBytes, d_sortedKeys.ptr, d_hitKeys.ptr, d_sortedScores.ptr, d_hitScores.ptr,
            d_numUnique.ptr, MaxInt32Op{}, static_cast<int>(hitQueueCapacity), computeStreamHandle
        ));
        const size_t maxCubBytes = std::max(scanBytes, std::max(sortBytes, reduceBytes));
        d_cubTempStorage.allocate(deviceId, std::max<size_t>(maxCubBytes, 1024));
        CUDACHECK(cudaStreamSynchronize(computeStreamHandle));
    }

    void buildQueryIndex(
        const std::vector<uint8_t>& h_querySeqs,
        const std::vector<int8_t>& h_queryBiases,
        const std::vector<uint32_t>& h_queryOffsets,
        const std::vector<int32_t>& h_queryLengths,
        bool hasBiases,
        uint32_t topN,
        int32_t minScore,
        uint32_t maxBucketCap
    ) {
        CUDACHECK(cudaSetDevice(deviceId));
        const cudaStream_t computeStreamHandle = computeStream->getStream();
        const uint32_t numQueries = static_cast<uint32_t>(h_queryLengths.size());

        // Free previous chunk's seed tables before resizing per-query arrays to prevent chunk-boundary OOM.
        for (int shapeIdx = 0; shapeIdx < NUM_SHAPES; ++shapeIdx) {
            d_seedEntries[shapeIdx].free();
        }

        d_querySeqs.ensure(deviceId, std::max<size_t>(1, h_querySeqs.size()));
        if (hasBiases) {
            d_queryBiases.ensure(deviceId, std::max<size_t>(1, h_queryBiases.size()));
        }
        d_queryOffsets.ensure(deviceId, std::max<size_t>(1, numQueries));
        d_queryLengths.ensure(deviceId, std::max<size_t>(1, numQueries));
        d_queryRunStart.ensure(deviceId, std::max<size_t>(1, numQueries));
        d_queryRunEnd.ensure(deviceId, std::max<size_t>(1, numQueries));
        d_topScores.ensure(deviceId, std::max<size_t>(1, static_cast<size_t>(numQueries) * topN));
        d_topIds.ensure(deviceId, std::max<size_t>(1, static_cast<size_t>(numQueries) * topN));
        d_topCounts.ensure(deviceId, std::max<size_t>(1, numQueries));
        d_queryMinTopScore.ensure(deviceId, std::max<size_t>(1, numQueries));

        if (!h_querySeqs.empty()) {
            CUDACHECK(cudaMemcpyAsync(
                d_querySeqs.ptr, h_querySeqs.data(), h_querySeqs.size() * sizeof(uint8_t), cudaMemcpyHostToDevice, computeStreamHandle
            ));
        }
        if (hasBiases && !h_queryBiases.empty()) {
            CUDACHECK(cudaMemcpyAsync(
                d_queryBiases.ptr, h_queryBiases.data(), h_queryBiases.size() * sizeof(int8_t), cudaMemcpyHostToDevice, computeStreamHandle
            ));
        }
        CUDACHECK(cudaMemcpyAsync(
            d_queryOffsets.ptr, h_queryOffsets.data(), numQueries * sizeof(uint32_t), cudaMemcpyHostToDevice, computeStreamHandle
        ));
        CUDACHECK(cudaMemcpyAsync(
            d_queryLengths.ptr, h_queryLengths.data(), numQueries * sizeof(int32_t), cudaMemcpyHostToDevice, computeStreamHandle
        ));
        CUDACHECK(cudaMemsetAsync(d_topCounts.ptr, 0, numQueries * sizeof(uint32_t), computeStreamHandle));

        const int initBlocks = std::max<int>(1, static_cast<int>((numQueries + 255u) / 256u));
        initQueryMinScoresKernel<<<initBlocks, 256, 0, computeStreamHandle>>>(d_queryMinTopScore.ptr, numQueries, minScore);
        CUDACHECKASYNC;

        const uint32_t bloomWordMask = bloomWords64 - 1u;
        const int indexGridBlocks = std::max<int>(
            1, std::min<int>(std::max<int>(1, numSMs * 8), static_cast<int>((numQueries + 7u) / 8u))
        );

        for (int shapeIdx = 0; shapeIdx < NUM_SHAPES; ++shapeIdx) {
            CUDACHECK(cudaMemsetAsync(
                d_blooms[shapeIdx].ptr, 0, static_cast<size_t>(bloomWords64) * sizeof(uint64_t), computeStreamHandle
            ));
            CUDACHECK(cudaMemsetAsync(
                d_bucketCounts.ptr, 0, (static_cast<size_t>(NUM_BUCKETS) + 1) * sizeof(uint32_t), computeStreamHandle
            ));

            launchCountQuerySeeds(
                shapeIdx, indexGridBlocks, computeStreamHandle,
                d_querySeqs.ptr, d_queryOffsets.ptr, d_queryLengths.ptr, numQueries,
                d_aaToReduced11.ptr, bloomWordMask, d_blooms[shapeIdx].ptr, d_bucketCounts.ptr
            );

            if (maxBucketCap > 0) {
                const int clampBlocks = static_cast<int>((NUM_BUCKETS + 255u) / 256u);
                clampBucketCountsKernel<<<clampBlocks, 256, 0, computeStreamHandle>>>(d_bucketCounts.ptr, NUM_BUCKETS, maxBucketCap);
                CUDACHECKASYNC;
            }

            size_t scanBytes = d_cubTempStorage.capacity;
            CUDACHECK(cub::DeviceScan::ExclusiveSum(
                d_cubTempStorage.ptr, scanBytes, d_bucketCounts.ptr, d_bucketOffsets[shapeIdx].ptr,
                static_cast<int>(NUM_BUCKETS + 1), computeStreamHandle
            ));

            CUDACHECK(cudaMemcpyAsync(
                h_deviceCounters.ptr + COUNTER_HIT_COUNT,
                d_bucketOffsets[shapeIdx].ptr + NUM_BUCKETS,
                sizeof(uint32_t),
                cudaMemcpyDeviceToHost,
                computeStreamHandle
            ));
            CUDACHECK(cudaStreamSynchronize(computeStreamHandle));

            // Safe in uint32_t because maxChunkChars <= 1.5e9 < UINT32_MAX (at most 1 seed/residue/shape).
            const uint32_t totalSeeds = h_deviceCounters.ptr[COUNTER_HIT_COUNT];
            d_seedEntries[shapeIdx].ensure(deviceId, std::max<size_t>(1, totalSeeds));
            if (totalSeeds > 0) {
                CUDACHECK(cudaMemsetAsync(
                    d_bucketCounts.ptr, 0, static_cast<size_t>(NUM_BUCKETS) * sizeof(uint32_t), computeStreamHandle
                ));
                launchFillQuerySeeds(
                    shapeIdx, indexGridBlocks, computeStreamHandle,
                    d_querySeqs.ptr, d_queryOffsets.ptr, d_queryLengths.ptr, numQueries,
                    d_aaToReduced11.ptr, d_bucketOffsets[shapeIdx].ptr, d_bucketCounts.ptr, d_seedEntries[shapeIdx].ptr
                );
            }
        }
        CUDACHECK(cudaStreamSynchronize(computeStreamHandle));
    }

    void stageAndTransferTargetBatch(
        int slotIdx,
        const TargetBatchSpan& batch,
        const char* targetData,
        const size_t* targetOffsets,
        const int32_t* targetLengths
    ) {
        CUDACHECK(cudaSetDevice(deviceId));
        const cudaStream_t copyStreamHandle = copyStream->getStream();
        // Ensure prior H2D copy from this pinned slot has completed before refilling it.
        CUDACHECK(cudaEventSynchronize(copyDoneEvent[slotIdx]->getEvent()));

        if (batch.charBytes > 0) {
            std::memcpy(h_targetChars[slotIdx].ptr, targetData + batch.charBase, batch.charBytes);
        }
        for (size_t seqIdx = 0; seqIdx < batch.seqCount; ++seqIdx) {
            const size_t relOffset = targetOffsets[batch.seqBegin + seqIdx] - batch.charBase;
            h_targetOffsets[slotIdx].ptr[seqIdx] = static_cast<uint32_t>(relOffset);
            const size_t rawLen = static_cast<size_t>(std::max<int32_t>(0, targetLengths[batch.seqBegin + seqIdx]));
            const size_t maxAvailable = (relOffset < batch.charBytes) ? (batch.charBytes - relOffset) : 0;
            h_targetLengths[slotIdx].ptr[seqIdx] = static_cast<int32_t>(std::min(rawLen, maxAvailable));
        }

        // Wait until computeStream has finished reading the device side of this slot.
        CUDACHECK(cudaStreamWaitEvent(copyStreamHandle, computeDoneEvent[slotIdx]->getEvent(), 0));
        if (batch.charBytes > 0) {
            CUDACHECK(cudaMemcpyAsync(
                d_targetChars[slotIdx].ptr, h_targetChars[slotIdx].ptr, batch.charBytes, cudaMemcpyHostToDevice, copyStreamHandle
            ));
        }
        CUDACHECK(cudaMemcpyAsync(
            d_targetLengths[slotIdx].ptr, h_targetLengths[slotIdx].ptr,
            batch.seqCount * sizeof(int32_t), cudaMemcpyHostToDevice, copyStreamHandle
        ));
        CUDACHECK(cudaMemcpyAsync(
            d_targetOffsets[slotIdx].ptr, h_targetOffsets[slotIdx].ptr,
            batch.seqCount * sizeof(uint32_t), cudaMemcpyHostToDevice, copyStreamHandle
        ));
        CUDACHECK(cudaEventRecord(copyDoneEvent[slotIdx]->getEvent(), copyStreamHandle));
    }

    void reduceAndMergeHits(uint32_t validHits, uint32_t numQueries, uint32_t topN) {
        const cudaStream_t computeStreamHandle = computeStream->getStream();
        // Compute tight endBit for radix sort: 32 bits for targetId + bits needed for numQueries.
        int queryIdBits = 1;
        while (queryIdBits < 32 && (1u << queryIdBits) < numQueries) {
            ++queryIdBits;
        }
        const int endBit = 32 + queryIdBits;

        size_t sortBytes = d_cubTempStorage.capacity;
        CUDACHECK(cub::DeviceRadixSort::SortPairs(
            d_cubTempStorage.ptr, sortBytes,
            d_hitKeys.ptr, d_sortedKeys.ptr,
            d_hitScores.ptr, d_sortedScores.ptr,
            static_cast<int>(validHits), 0, endBit, computeStreamHandle
        ));

        size_t reduceBytes = d_cubTempStorage.capacity;
        CUDACHECK(cub::DeviceReduce::ReduceByKey(
            d_cubTempStorage.ptr, reduceBytes,
            d_sortedKeys.ptr, d_hitKeys.ptr,
            d_sortedScores.ptr, d_hitScores.ptr,
            d_numUnique.ptr, MaxInt32Op{},
            static_cast<int>(validHits), computeStreamHandle
        ));

        CUDACHECK(cudaMemcpyAsync(
            h_deviceCounters.ptr + COUNTER_UNIQUE_COUNT,
            d_numUnique.ptr,
            sizeof(uint32_t),
            cudaMemcpyDeviceToHost,
            computeStreamHandle
        ));
        CUDACHECK(cudaStreamSynchronize(computeStreamHandle));

        const uint32_t numUnique = h_deviceCounters.ptr[COUNTER_UNIQUE_COUNT];
        if (numUnique == 0) {
            return;
        }

        CUDACHECK(cudaMemsetAsync(d_queryRunStart.ptr, 0, numQueries * sizeof(uint32_t), computeStreamHandle));
        CUDACHECK(cudaMemsetAsync(d_queryRunEnd.ptr, 0, numQueries * sizeof(uint32_t), computeStreamHandle));

        const int runBlocks = std::max<int>(1, static_cast<int>((numUnique + 255u) / 256u));
        findQueryRunBoundsKernel<<<runBlocks, 256, 0, computeStreamHandle>>>(
            d_hitKeys.ptr, numUnique, d_queryRunStart.ptr, d_queryRunEnd.ptr
        );
        CUDACHECKASYNC;

        const int mergeBlocks = std::max<int>(1, static_cast<int>((numQueries + 255u) / 256u));
        mergeTopNKernel<<<mergeBlocks, 256, 0, computeStreamHandle>>>(
            numQueries, topN,
            d_queryRunStart.ptr, d_queryRunEnd.ptr,
            d_hitKeys.ptr, d_hitScores.ptr,
            d_topScores.ptr, d_topIds.ptr, d_topCounts.ptr, d_queryMinTopScore.ptr
        );
        CUDACHECKASYNC;
    }

    void scanTargetBatches(
        const std::vector<TargetBatchSpan>& batches,
        const char* targetData,
        const size_t* targetOffsets,
        const int32_t* targetLengths,
        uint32_t numQueries,
        bool hasBiases,
        uint32_t topN,
        int xDrop
    ) {
        if (batches.empty()) {
            return;
        }
        CUDACHECK(cudaSetDevice(deviceId));
        const cudaStream_t computeStreamHandle = computeStream->getStream();

        ScanParams scanParams{};
        scanParams.querySeqs = d_querySeqs.ptr;
        scanParams.queryBiases = hasBiases ? d_queryBiases.ptr : nullptr;
        scanParams.queryOffsets = d_queryOffsets.ptr;
        scanParams.queryLengths = d_queryLengths.ptr;
        for (int shapeIdx = 0; shapeIdx < NUM_SHAPES; ++shapeIdx) {
            scanParams.tables.blooms[shapeIdx] = d_blooms[shapeIdx].ptr;
            scanParams.tables.bucketOffsets[shapeIdx] = d_bucketOffsets[shapeIdx].ptr;
            scanParams.tables.seedEntries[shapeIdx] = d_seedEntries[shapeIdx].ptr;
        }
        scanParams.tables.bloomWordMask = bloomWords64 - 1u;
        scanParams.queryMinTopScore = d_queryMinTopScore.ptr;
        scanParams.xDrop = xDrop;
        scanParams.hitQueueCapacity = hitQueueCapacity;
        scanParams.hitCount = d_hitCount.ptr;
        scanParams.hitKeys = d_hitKeys.ptr;
        scanParams.hitScores = d_hitScores.ptr;

        // Prime batch 0 into slot 0.
        stageAndTransferTargetBatch(0, batches[0], targetData, targetOffsets, targetLengths);

        const int maxScanGridBlocks = std::max<int>(1, numSMs * 12);
        // Start with a moderate sub-batch so d_queryMinTopScore tightens quickly without initial queue overflow.
        size_t adaptiveSubBatchSize = 65536ull;

        for (size_t batchIdx = 0; batchIdx < batches.size(); ++batchIdx) {
            const int currentSlot = static_cast<int>(batchIdx & 1u);
            const TargetBatchSpan& batch = batches[batchIdx];

            // Compute stream waits for current slot's H2D transfer.
            CUDACHECK(cudaStreamWaitEvent(computeStreamHandle, copyDoneEvent[currentSlot]->getEvent(), 0));

            size_t subBatchOffset = 0;
            bool prefetchedNext = false;

            while (subBatchOffset < batch.seqCount) {
                const size_t subBatchCount = std::min(adaptiveSubBatchSize, batch.seqCount - subBatchOffset);
                CUDACHECK(cudaMemsetAsync(d_hitCount.ptr, 0, sizeof(uint32_t), computeStreamHandle));

                const int scanGridBlocks = std::max<int>(
                    1, std::min<int>(maxScanGridBlocks, static_cast<int>((subBatchCount + 7u) / 8u))
                );
                scanTargetBatchKernel<<<scanGridBlocks, SCAN_BLOCK_THREADS, 0, computeStreamHandle>>>(
                    d_targetChars[currentSlot].ptr,
                    d_targetOffsets[currentSlot].ptr,
                    d_targetLengths[currentSlot].ptr,
                    static_cast<uint32_t>(subBatchOffset),
                    static_cast<uint32_t>(subBatchCount),
                    static_cast<uint32_t>(batch.seqBegin),
                    d_subMat.ptr,
                    d_aaToReduced11.ptr,
                    scanParams
                );
                CUDACHECKASYNC;

                CUDACHECK(cudaMemcpyAsync(
                    h_deviceCounters.ptr + COUNTER_HIT_COUNT,
                    d_hitCount.ptr,
                    sizeof(uint32_t),
                    cudaMemcpyDeviceToHost,
                    computeStreamHandle
                ));

                // Overlap host staging + async H2D copy of batchIdx+1 with the GPU scan of batchIdx.
                if (!prefetchedNext && (batchIdx + 1) < batches.size()) {
                    const int nextSlot = static_cast<int>((batchIdx + 1) & 1u);
                    stageAndTransferTargetBatch(nextSlot, batches[batchIdx + 1], targetData, targetOffsets, targetLengths);
                    prefetchedNext = true;
                }

                CUDACHECK(cudaStreamSynchronize(computeStreamHandle));
                const uint32_t producedHits = h_deviceCounters.ptr[COUNTER_HIT_COUNT];

                if (producedHits > hitQueueCapacity && subBatchCount > 1) {
                    // Hit queue overflowed: halve sub-batch size and re-scan so zero hits are lost.
                    adaptiveSubBatchSize = std::max<size_t>(1, subBatchCount / 2);
                    continue;
                }

                const uint32_t validHits = std::min(producedHits, hitQueueCapacity);
                if (validHits > 0) {
                    reduceAndMergeHits(validHits, numQueries, topN);
                }

                subBatchOffset += subBatchCount;
                if (subBatchCount == adaptiveSubBatchSize
                    && producedHits < hitQueueCapacity / 4
                    && adaptiveSubBatchSize < maxBatchSeqs) {
                    adaptiveSubBatchSize = std::min(maxBatchSeqs, adaptiveSubBatchSize * 2);
                }
            }

            // Signal that device buffers for currentSlot can now be overwritten by batchIdx+2.
            CUDACHECK(cudaEventRecord(computeDoneEvent[currentSlot]->getEvent(), computeStreamHandle));
        }

        CUDACHECK(cudaStreamSynchronize(computeStreamHandle));
    }

    void downloadTopResults(uint32_t numQueries, uint32_t topN) {
        CUDACHECK(cudaSetDevice(deviceId));
        const cudaStream_t computeStreamHandle = computeStream->getStream();
        h_topScores.resize(static_cast<size_t>(numQueries) * topN);
        h_topIds.resize(static_cast<size_t>(numQueries) * topN);
        h_topCounts.resize(numQueries);

        CUDACHECK(cudaMemcpyAsync(
            h_topCounts.data(), d_topCounts.ptr, numQueries * sizeof(uint32_t), cudaMemcpyDeviceToHost, computeStreamHandle
        ));
        CUDACHECK(cudaMemcpyAsync(
            h_topScores.data(), d_topScores.ptr,
            static_cast<size_t>(numQueries) * topN * sizeof(int32_t), cudaMemcpyDeviceToHost, computeStreamHandle
        ));
        CUDACHECK(cudaMemcpyAsync(
            h_topIds.data(), d_topIds.ptr,
            static_cast<size_t>(numQueries) * topN * sizeof(uint32_t), cudaMemcpyDeviceToHost, computeStreamHandle
        ));
        CUDACHECK(cudaStreamSynchronize(computeStreamHandle));
    }
};

} // namespace seeded_detail

void runSeededUngappedSearch(
    const std::vector<int>& deviceIds,
    const char* targetData,
    const size_t* targetOffsets,
    const int32_t* targetLengths,
    size_t numTargets,
    size_t targetDataBytes,
    size_t numQueries,
    const unsigned char* const* querySeqs,
    const int8_t* const* queryBiases,
    const int* queryLengths,
    const int8_t subMat21x21[441],
    const Marv::SeededSearchConfig& config,
    const std::function<void(size_t queryIdx, const Marv::Result* results, size_t count)>& onQueryResults
) {
    using namespace seeded_detail;

    if (numQueries == 0) {
        return;
    }
    if (numTargets == 0 || config.topN <= 0) {
        for (size_t queryIdx = 0; queryIdx < numQueries; ++queryIdx) {
            onQueryResults(queryIdx, nullptr, 0);
        }
        return;
    }
    if (deviceIds.empty()) {
        throw std::runtime_error("libmarv: no GPU devices available for seeded ungapped search");
    }

    // Compute max single target length and total seedable target positions; early-exit if no target can form a seed.
    size_t maxSingleTargetBytes = 0;
    size_t totalSeedablePositions = 0;
    for (size_t targetIdx = 0; targetIdx < numTargets; ++targetIdx) {
        const int32_t seqLen = std::max<int32_t>(0, targetLengths[targetIdx]);
        const size_t seqBytes = static_cast<size_t>(seqLen);
        if (seqBytes > maxSingleTargetBytes) {
            maxSingleTargetBytes = seqBytes;
        }
        if (seqLen >= MIN_SEED_SPAN) {
            totalSeedablePositions += static_cast<size_t>(seqLen - MIN_SEED_SPAN + 1);
        }
    }
    if (totalSeedablePositions == 0) {
        for (size_t queryIdx = 0; queryIdx < numQueries; ++queryIdx) {
            onQueryResults(queryIdx, nullptr, 0);
        }
        return;
    }

    // Sanitize caller-supplied reduced-alphabet LUT so device code is guaranteed classes in [0..10] or INVALID_REDUCED_CLASS.
    uint8_t sanitizedAaToReduced11[NUM_STANDARD_AA];
    for (size_t aaIdx = 0; aaIdx < NUM_STANDARD_AA; ++aaIdx) {
        const uint8_t reducedClass = config.aaToReduced11[aaIdx];
        sanitizedAaToReduced11[aaIdx] = (reducedClass < 11u) ? reducedClass : INVALID_REDUCED_CLASS;
    }

    ScopedDeviceGuard deviceGuard;
    const int numGpus = static_cast<int>(deviceIds.size());
    const uint32_t topN = static_cast<uint32_t>(std::min<size_t>(static_cast<size_t>(config.topN), numTargets));

    size_t totalQueryChars = 0;
    for (size_t queryIdx = 0; queryIdx < numQueries; ++queryIdx) {
        totalQueryChars += static_cast<size_t>(std::max(0, queryLengths[queryIdx]));
    }

    // Query free VRAM across all devices to size Bloom filters, hit queues, and query chunks safely.
    size_t minFreeMemBytes = SIZE_MAX;
    for (int gpuIdx = 0; gpuIdx < numGpus; ++gpuIdx) {
        CUDACHECK(cudaSetDevice(deviceIds[gpuIdx]));
        size_t freeMem = 0;
        size_t totalMem = 0;
        CUDACHECK(cudaMemGetInfo(&freeMem, &totalMem));
        minFreeMemBytes = std::min(minFreeMemBytes, freeMem);
    }

    const uint32_t bloomWords64 = selectBloomWords64(minFreeMemBytes, totalQueryChars);
    uint32_t hitQueueCapacity = 8'000'000u;
    if (minFreeMemBytes >= (28ull << 30)) {
        hitQueueCapacity = 32'000'000u;
    } else if (minFreeMemBytes >= (14ull << 30)) {
        hitQueueCapacity = 16'000'000u;
    }

    const size_t maxBatchBytes = std::max<size_t>(64ull << 20, maxSingleTargetBytes + 64);
    const size_t maxBatchSeqs = 2'000'000ull;

    // Partition target sequences across GPUs evenly by seedable positions (important when DB is sorted by length).
    std::vector<size_t> gpuTargetRange(numGpus + 1, 0);
    gpuTargetRange[0] = 0;
    gpuTargetRange[numGpus] = numTargets;
    if (numGpus > 1) {
        size_t accumulatedWork = 0;
        int currentGpu = 1;
        for (size_t targetIdx = 0; targetIdx < numTargets && currentGpu < numGpus; ++targetIdx) {
            const int32_t seqLen = targetLengths[targetIdx];
            if (seqLen >= MIN_SEED_SPAN) {
                accumulatedWork += static_cast<size_t>(seqLen - MIN_SEED_SPAN + 1);
            }
            while (currentGpu < numGpus
                   && accumulatedWork * static_cast<size_t>(numGpus)
                      >= totalSeedablePositions * static_cast<size_t>(currentGpu)) {
                gpuTargetRange[currentGpu] = targetIdx + 1;
                ++currentGpu;
            }
        }
        while (currentGpu < numGpus) {
            gpuTargetRange[currentGpu++] = numTargets;
        }
    }

    std::vector<std::vector<TargetBatchSpan>> gpuTargetBatches(numGpus);
    for (int gpuIdx = 0; gpuIdx < numGpus; ++gpuIdx) {
        gpuTargetBatches[gpuIdx] = buildTargetBatches(
            targetOffsets, targetLengths,
            gpuTargetRange[gpuIdx], gpuTargetRange[gpuIdx + 1],
            targetDataBytes, maxBatchBytes, maxBatchSeqs
        );
    }

    // Initialize one independent GPU context per device.
    std::vector<std::unique_ptr<GpuSeededContext>> contexts(numGpus);
    for (int gpuIdx = 0; gpuIdx < numGpus; ++gpuIdx) {
        contexts[gpuIdx] = std::make_unique<GpuSeededContext>();
        contexts[gpuIdx]->init(
            deviceIds[gpuIdx], bloomWords64, hitQueueCapacity, maxBatchBytes, maxBatchSeqs,
            subMat21x21, sanitizedAaToReduced11
        );
    }

    // Re-measure free VRAM after fixed tables are allocated to size query chunks safely.
    size_t postInitMinFreeBytes = SIZE_MAX;
    for (int gpuIdx = 0; gpuIdx < numGpus; ++gpuIdx) {
        CUDACHECK(cudaSetDevice(deviceIds[gpuIdx]));
        size_t freeMem = 0;
        size_t totalMem = 0;
        CUDACHECK(cudaMemGetInfo(&freeMem, &totalMem));
        postInitMinFreeBytes = std::min(postInitMinFreeBytes, freeMem);
    }
    const size_t safetyMarginBytes = std::min<size_t>(postInitMinFreeBytes / 4, 2ull << 30);
    const size_t queryChunkVramBudget = (postInitMinFreeBytes > safetyMarginBytes)
        ? (postInitMinFreeBytes - safetyMarginBytes)
        : (256ull << 20);
    // Keep Bloom fill ratio <= ~35% (for k=5) so false-positive rate stays < 0.5%, and stay within uint32 offsets.
    const size_t maxChunkChars = std::min<size_t>(1'500'000'000ull, (static_cast<size_t>(bloomWords64) * 64ull) / 8ull);

    const bool hasBiases = (queryBiases != nullptr);
    const uint32_t maxBucketCap = (config.maxBucketCap > 0) ? static_cast<uint32_t>(config.maxBucketCap) : 0u;

    // Reusable host packing and mini-batch merge buffers (bounded <= 64 MiB, zero per-query heap allocations).
    const size_t mergeMiniBatchQueries = std::max<size_t>(
        1ull,
        std::min<size_t>(
            MERGE_MINI_BATCH_QUERIES,
            (64ull << 20) / std::max<size_t>(1ull, static_cast<size_t>(topN) * sizeof(Marv::Result))
        )
    );
    std::vector<uint8_t> h_querySeqs;
    std::vector<int8_t> h_queryBiases;
    std::vector<uint32_t> h_queryOffsets;
    std::vector<int32_t> h_queryLengths;
    std::vector<Marv::Result> mergeScratch(mergeMiniBatchQueries * topN, Marv::Result(0, 0, -1, -1));
    std::vector<uint32_t> mergeCounts(mergeMiniBatchQueries, 0);

    size_t chunkBegin = 0;
    while (chunkBegin < numQueries) {
        size_t chunkEnd = chunkBegin;
        size_t chunkChars = 0;
        size_t estimatedVramBytes = 0;
        while (chunkEnd < numQueries) {
            const size_t queryLen = static_cast<size_t>(std::max(0, queryLengths[chunkEnd]));
            const size_t paddedLen = (queryLen + 3u) & ~size_t(3u);
            // Worst-case VRAM per query: 4 shapes * 8B SeedEntry/residue + seq/bias + topN heap + metadata.
            const size_t queryVramBytes = paddedLen * (1u + (hasBiases ? 1u : 0u))
                                        + queryLen * static_cast<size_t>(NUM_SHAPES) * sizeof(SeedEntry)
                                        + static_cast<size_t>(topN) * (sizeof(int32_t) + sizeof(uint32_t))
                                        + 64u;
            if (chunkEnd > chunkBegin
                && (estimatedVramBytes + queryVramBytes > queryChunkVramBudget
                    || chunkChars + paddedLen > maxChunkChars
                    || (chunkEnd - chunkBegin) >= 4'000'000ull)) {
                break;
            }
            chunkChars += paddedLen;
            estimatedVramBytes += queryVramBytes;
            ++chunkEnd;
        }

        const uint32_t chunkQueries = static_cast<uint32_t>(chunkEnd - chunkBegin);
        h_querySeqs.clear();
        h_querySeqs.reserve(chunkChars);
        if (hasBiases) {
            h_queryBiases.clear();
            h_queryBiases.reserve(chunkChars);
        }
        h_queryOffsets.resize(chunkQueries);
        h_queryLengths.resize(chunkQueries);

        for (uint32_t localQueryIdx = 0; localQueryIdx < chunkQueries; ++localQueryIdx) {
            const size_t globalQueryIdx = chunkBegin + localQueryIdx;
            const int queryLen = std::max(0, queryLengths[globalQueryIdx]);
            h_queryOffsets[localQueryIdx] = static_cast<uint32_t>(h_querySeqs.size());
            h_queryLengths[localQueryIdx] = queryLen;
            if (queryLen > 0) {
                h_querySeqs.insert(h_querySeqs.end(), querySeqs[globalQueryIdx], querySeqs[globalQueryIdx] + queryLen);
                if (hasBiases) {
                    if (queryBiases[globalQueryIdx] != nullptr) {
                        h_queryBiases.insert(
                            h_queryBiases.end(), queryBiases[globalQueryIdx], queryBiases[globalQueryIdx] + queryLen
                        );
                    } else {
                        h_queryBiases.insert(h_queryBiases.end(), static_cast<size_t>(queryLen), 0);
                    }
                }
            }
            // Keep each packed query 4-byte aligned.
            while ((h_querySeqs.size() & 3u) != 0u) {
                h_querySeqs.push_back(INVALID_AA_CODE);
                if (hasBiases) {
                    h_queryBiases.push_back(0);
                }
            }
        }

        // Run all GPUs in parallel on this query chunk; parallel-for ensures all GPUs run even if OMP_THREAD_LIMIT < numGpus.
        std::exception_ptr threadError = nullptr;
        std::mutex errorMutex;

#if defined(_OPENMP)
        #pragma omp parallel for num_threads(numGpus) schedule(static, 1)
#endif
        for (int gpuIdx = 0; gpuIdx < numGpus; ++gpuIdx) {
            try {
                contexts[gpuIdx]->buildQueryIndex(
                    h_querySeqs, h_queryBiases, h_queryOffsets, h_queryLengths,
                    hasBiases, topN, config.minScore, maxBucketCap
                );
                contexts[gpuIdx]->scanTargetBatches(
                    gpuTargetBatches[gpuIdx], targetData, targetOffsets, targetLengths,
                    chunkQueries, hasBiases, topN, config.xDrop
                );
                contexts[gpuIdx]->downloadTopResults(chunkQueries, topN);
            } catch (...) {
                std::lock_guard<std::mutex> lock(errorMutex);
                if (!threadError) {
                    threadError = std::current_exception();
                }
            }
        }

        if (threadError) {
            std::rethrow_exception(threadError);
        }

        // Merge and sort per-GPU heaps in bounded flat mini-batches, then emit in ascending query order.
        const auto isBetterResult = [](const Marv::Result& lhs, const Marv::Result& rhs) noexcept {
            if (lhs.score != rhs.score) {
                return lhs.score > rhs.score;
            }
            return lhs.id < rhs.id;
        };

        for (uint32_t miniBatchBegin = 0; miniBatchBegin < chunkQueries; miniBatchBegin += static_cast<uint32_t>(mergeMiniBatchQueries)) {
            const uint32_t miniBatchCount = std::min<uint32_t>(
                static_cast<uint32_t>(mergeMiniBatchQueries), chunkQueries - miniBatchBegin
            );

#if defined(_OPENMP)
            #pragma omp parallel
#endif
            {
                std::vector<Marv::Result> threadCombined;
                if (numGpus > 1) {
                    threadCombined.reserve(static_cast<size_t>(numGpus) * topN);
                }

#if defined(_OPENMP)
                #pragma omp for schedule(dynamic, 256)
#endif
                for (int64_t offset = 0; offset < static_cast<int64_t>(miniBatchCount); ++offset) {
                    const uint32_t localQueryIdx = miniBatchBegin + static_cast<uint32_t>(offset);
                    Marv::Result* outBegin = mergeScratch.data() + static_cast<size_t>(offset) * topN;

                    if (numGpus == 1) {
                        const uint32_t count = contexts[0]->h_topCounts[localQueryIdx];
                        const int32_t* scoresPtr = contexts[0]->h_topScores.data() + static_cast<size_t>(localQueryIdx) * topN;
                        const uint32_t* idsPtr = contexts[0]->h_topIds.data() + static_cast<size_t>(localQueryIdx) * topN;
                        for (uint32_t hitIdx = 0; hitIdx < count; ++hitIdx) {
                            outBegin[hitIdx] = Marv::Result(idsPtr[hitIdx], scoresPtr[hitIdx], -1, -1);
                        }
                        std::sort(outBegin, outBegin + count, isBetterResult);
                        mergeCounts[offset] = count;
                    } else {
                        threadCombined.clear();
                        for (int gpuIdx = 0; gpuIdx < numGpus; ++gpuIdx) {
                            const uint32_t count = contexts[gpuIdx]->h_topCounts[localQueryIdx];
                            const int32_t* scoresPtr = contexts[gpuIdx]->h_topScores.data() + static_cast<size_t>(localQueryIdx) * topN;
                            const uint32_t* idsPtr = contexts[gpuIdx]->h_topIds.data() + static_cast<size_t>(localQueryIdx) * topN;
                            for (uint32_t hitIdx = 0; hitIdx < count; ++hitIdx) {
                                threadCombined.emplace_back(idsPtr[hitIdx], scoresPtr[hitIdx], -1, -1);
                            }
                        }
                        const uint32_t keptCount = static_cast<uint32_t>(std::min<size_t>(threadCombined.size(), topN));
                        if (threadCombined.size() > topN) {
                            std::partial_sort(
                                threadCombined.begin(), threadCombined.begin() + keptCount, threadCombined.end(), isBetterResult
                            );
                        } else {
                            std::sort(threadCombined.begin(), threadCombined.end(), isBetterResult);
                        }
                        for (uint32_t hitIdx = 0; hitIdx < keptCount; ++hitIdx) {
                            outBegin[hitIdx] = threadCombined[hitIdx];
                        }
                        mergeCounts[offset] = keptCount;
                    }
                }
            }

            for (uint32_t offset = 0; offset < miniBatchCount; ++offset) {
                const Marv::Result* outBegin = mergeScratch.data() + static_cast<size_t>(offset) * topN;
                onQueryResults(chunkBegin + miniBatchBegin + offset, outBegin, mergeCounts[offset]);
            }
        }

        chunkBegin = chunkEnd;
    }
}

LIBMARV_NAMESPACE_END
