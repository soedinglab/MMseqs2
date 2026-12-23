#ifndef LIBMARV_SEEDED_SEARCH_CORE_CUH
#define LIBMARV_SEEDED_SEARCH_CORE_CUH

#include <cstddef>
#include <cstdint>

#if defined(__CUDACC__) || defined(__HIPCC__)
    #define MARV_HD __host__ __device__ __forceinline__
#else
    #define MARV_HD inline
#endif

namespace libmarv_seeded_core {

// Spaced-seed parameters (DIAMOND-11 reduced alphabet, weight 12).
inline constexpr int NUM_SHAPES = 4;
inline constexpr int SEED_WEIGHT = 12;
inline constexpr int MIN_SEED_SPAN = 15;
inline constexpr int MAX_SEED_SPAN = 21;
inline constexpr uint8_t NUM_STANDARD_AA = 20u;
inline constexpr uint8_t INVALID_AA_CODE = 20u;
inline constexpr uint8_t INVALID_REDUCED_CLASS = 255u;

// Low-complexity seed filter thresholds.
inline constexpr int MIN_DISTINCT_CLASSES = 4;
inline constexpr uint64_t MAX_SINGLE_CLASS_COUNT = 6ULL; // reject if any class appears >= 7 times

// 26 bucket bits + 16 tag bits = 42 bits >= log2(11^12) (41.51 bits).
// Because bijectiveHash42 is an exact bijection on [0, 2^42), (bucket, tag) uniquely identifies every 12-mer.
inline constexpr int BUCKET_BITS = 26;
inline constexpr uint32_t NUM_BUCKETS = 1u << BUCKET_BITS;
inline constexpr uint32_t BUCKET_MASK = NUM_BUCKETS - 1u;

// Maximum 24-bit right-endpoint stored in the per-warp diagonal deduplication cache.
inline constexpr uint32_t DIAG_CACHE_POS_MASK = 0xFFFFFFu;

struct alignas(8) SeedEntry {
    uint32_t queryId;
    uint16_t queryPos;
    uint16_t tag;
};
static_assert(sizeof(SeedEntry) == 8, "SeedEntry must be packed to 8 bytes");
static_assert(alignof(SeedEntry) == 8, "SeedEntry must be 8-byte aligned for single 64-bit loads");
static_assert(offsetof(SeedEntry, queryId) == 0, "SeedEntry::queryId must be at offset 0");
static_assert(offsetof(SeedEntry, queryPos) == 4, "SeedEntry::queryPos must be at offset 4");
static_assert(offsetof(SeedEntry, tag) == 6, "SeedEntry::tag must be at offset 6");

[[nodiscard]] MARV_HD constexpr uint64_t packSeedEntry(const SeedEntry& entry) noexcept {
    return static_cast<uint64_t>(entry.queryId)
         | (static_cast<uint64_t>(entry.queryPos) << 32)
         | (static_cast<uint64_t>(entry.tag) << 48);
}

[[nodiscard]] MARV_HD constexpr SeedEntry unpackSeedEntry(uint64_t packed) noexcept {
    return SeedEntry{
        static_cast<uint32_t>(packed & 0xFFFFFFFFULL),
        static_cast<uint16_t>((packed >> 32) & 0xFFFFULL),
        static_cast<uint16_t>(packed >> 48)
    };
}

// Compile-time spans and active residue offsets for the 4 weight-12 spaced seed shapes.
// Implemented as constexpr functions (not namespace-scope arrays) so NVCC/HIPCC never emit host-only symbol references in device code.
// All 4 shapes share active offsets 0 and 1, enabling a single fast masked-residue early exit.
[[nodiscard]] MARV_HD constexpr int shapeSpan(int shapeIdx) noexcept {
    switch (shapeIdx) {
        case 0: return 15; // Shape 0: 111101101110111
        case 1: return 18; // Shape 1: 111011010011010111
        case 2: return 19; // Shape 2: 1110101100101010111
        default: return 21; // Shape 3: 110110010101001101011
    }
}

[[nodiscard]] MARV_HD constexpr uint8_t shapeOffset(int shapeIdx, int weightIdx) noexcept {
    switch (shapeIdx) {
        case 0:
            switch (weightIdx) {
                case 0: return 0; case 1: return 1; case 2: return 2; case 3: return 3;
                case 4: return 5; case 5: return 6; case 6: return 8; case 7: return 9;
                case 8: return 10; case 9: return 12; case 10: return 13; default: return 14;
            }
        case 1:
            switch (weightIdx) {
                case 0: return 0; case 1: return 1; case 2: return 2; case 3: return 4;
                case 4: return 5; case 5: return 7; case 6: return 10; case 7: return 11;
                case 8: return 13; case 9: return 15; case 10: return 16; default: return 17;
            }
        case 2:
            switch (weightIdx) {
                case 0: return 0; case 1: return 1; case 2: return 2; case 3: return 4;
                case 4: return 6; case 5: return 7; case 6: return 10; case 7: return 12;
                case 8: return 14; case 9: return 16; case 10: return 17; default: return 18;
            }
        default:
            switch (weightIdx) {
                case 0: return 0; case 1: return 1; case 2: return 3; case 3: return 4;
                case 4: return 7; case 5: return 9; case 6: return 11; case 7: return 14;
                case 8: return 15; case 9: return 17; case 10: return 19; default: return 20;
            }
    }
}

// Default DIAMOND-11 reduced amino acid alphabet mapped from MMseqs2 numeric encoding:
// MMseqs2: 0:A 1:C 2:D 3:E 4:F 5:G 6:H 7:I 8:K 9:L 10:M 11:N 12:P 13:Q 14:R 15:S 16:T 17:V 18:W 19:Y 20:X
// Classes: 0:[KREDQN], 1:[C], 2:[G], 3:[H], 4:[ILV], 5:[M], 6:[F], 7:[Y], 8:[W], 9:[P], 10:[STA]
[[nodiscard]] MARV_HD constexpr uint8_t defaultAminoAcidToReduced11(uint8_t aminoAcid) noexcept {
    switch (aminoAcid) {
        case  0: return 10; // A -> STA
        case  1: return  1; // C -> C
        case  2: return  0; // D -> KREDQN
        case  3: return  0; // E -> KREDQN
        case  4: return  6; // F -> F
        case  5: return  2; // G -> G
        case  6: return  3; // H -> H
        case  7: return  4; // I -> ILV
        case  8: return  0; // K -> KREDQN
        case  9: return  4; // L -> ILV
        case 10: return  5; // M -> M
        case 11: return  0; // N -> KREDQN
        case 12: return  9; // P -> P
        case 13: return  0; // Q -> KREDQN
        case 14: return  0; // R -> KREDQN
        case 15: return 10; // S -> STA
        case 16: return 10; // T -> STA
        case 17: return  4; // V -> ILV
        case 18: return  8; // W -> W
        case 19: return  7; // Y -> Y
        default: return INVALID_REDUCED_CLASS;
    }
}

[[nodiscard]] MARV_HD uint8_t aminoAcidToReduced11(uint8_t aminoAcid, const uint8_t* aaToReduced11Lut) noexcept {
    if (aminoAcid >= NUM_STANDARD_AA) {
        return INVALID_REDUCED_CLASS;
    }
    return aaToReduced11Lut[aminoAcid];
}

[[nodiscard]] MARV_HD constexpr uint8_t aminoAcidToReduced11(uint8_t aminoAcid) noexcept {
    return defaultAminoAcidToReduced11(aminoAcid);
}

// Portable popcount for 32-bit unsigned integers.
[[nodiscard]] MARV_HD int popcount32(uint32_t value) noexcept {
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    return __popc(value);
#elif defined(__GNUC__) || defined(__clang__)
    return __builtin_popcount(value);
#else
    value = value - ((value >> 1) & 0x55555555u);
    value = (value & 0x33333333u) + ((value >> 2) & 0x33333333u);
    return static_cast<int>((((value + (value >> 4)) & 0x0F0F0F0Fu) * 0x01010101u) >> 24);
#endif
}

// Exact 42-bit bijection on [0, 2^42). Every step (xorshift-right and odd multiply mod 2^42) is invertible.
[[nodiscard]] MARV_HD uint64_t bijectiveHash42(uint64_t key) noexcept {
    constexpr uint64_t MASK42 = (1ULL << 42) - 1ULL;
    key &= MASK42;
    key ^= (key >> 21);
    key = (key * 0x243F6A8885A3ULL) & MASK42;
    key ^= (key >> 17);
    key = (key * 0x13198A2E0371ULL) & MASK42;
    key ^= (key >> 23);
    return key;
}

// 64-bit blocked Bloom filter addressing: 5 decorrelated bits inside a single 64-bit word -> 1 random DRAM read.
MARV_HD void bloomAddress64(
    uint64_t permuted42,
    uint32_t bloomWordMask,
    uint32_t& outWordIdx,
    uint64_t& outBitMask
) noexcept {
    outWordIdx = static_cast<uint32_t>(permuted42 & bloomWordMask);
    const uint64_t bitMix = (permuted42 >> 12) * 0x9E3779B97F4A7C15ULL;
    const uint32_t bit0 = static_cast<uint32_t>((bitMix >> 34) & 63u);
    const uint32_t bit1 = static_cast<uint32_t>((bitMix >> 40) & 63u);
    const uint32_t bit2 = static_cast<uint32_t>((bitMix >> 46) & 63u);
    const uint32_t bit3 = static_cast<uint32_t>((bitMix >> 52) & 63u);
    const uint32_t bit4 = static_cast<uint32_t>((bitMix >> 58) & 63u);
    outBitMask = (1ULL << bit0) | (1ULL << bit1) | (1ULL << bit2) | (1ULL << bit3) | (1ULL << bit4);
}

// 40-bit fingerprint of (queryId, diagonal) placed in bits [24..63] for lock-free 64-bit diagonal caching.
// Never returns ~0xFFFFFFULL (the empty sentinel) because the top 40 bits are mixed and masked to avoid UINT64_MAX.
[[nodiscard]] MARV_HD uint64_t hashDiagonalKey40(uint32_t queryId, int32_t diagonal) noexcept {
    uint64_t mixed = (static_cast<uint64_t>(queryId) << 32) | static_cast<uint32_t>(diagonal);
    mixed ^= mixed >> 33;
    mixed *= 0xFF51AFD7ED558CCDULL;
    mixed ^= mixed >> 33;
    mixed *= 0xC4CEB9FE1A85EC53ULL;
    mixed ^= mixed >> 33;
    uint64_t key40 = mixed & ~static_cast<uint64_t>(DIAG_CACHE_POS_MASK);
    if (key40 == ~static_cast<uint64_t>(DIAG_CACHE_POS_MASK)) {
        key40 = 0ULL;
    }
    return key40;
}

// Shared branch-minimized encoder for 12 reduced-alphabet classes (each in [0..10] or INVALID_REDUCED_CLASS).
// Uses 32-bit arithmetic for the first 9 base-11 digits (11^9 < 2^32) and a 2-op SWAR nibble test for the
// low-complexity single-class cap (rejects any class occurring >= 7 times).
MARV_HD bool encodeSeedFromReducedClasses(
    const uint8_t reducedClasses[SEED_WEIGHT],
    uint64_t& outPermuted42
) noexcept {
    // Valid classes are in [0..10] (high nibble == 0); INVALID_REDUCED_CLASS (255) has high nibble 0xF.
    uint32_t combinedClassBits = 0;
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
    #pragma unroll
#endif
    for (int weightIdx = 0; weightIdx < SEED_WEIGHT; ++weightIdx) {
        combinedClassBits |= static_cast<uint32_t>(reducedClasses[weightIdx]);
    }
    if ((combinedClassBits & 0xF0u) != 0u) {
        return false;
    }

    uint32_t seedKeyLow = 0;
    uint64_t classNibbleCounts = 0;
    uint32_t distinctClassMask = 0;

#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
    #pragma unroll
#endif
    for (int weightIdx = 0; weightIdx < 9; ++weightIdx) {
        const uint32_t reducedClass = static_cast<uint32_t>(reducedClasses[weightIdx]);
        seedKeyLow = seedKeyLow * 11u + reducedClass;
        distinctClassMask |= (1u << reducedClass);
        classNibbleCounts += (1ULL << (reducedClass * 4u));
    }

    uint64_t seedKey = static_cast<uint64_t>(seedKeyLow);
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
    #pragma unroll
#endif
    for (int weightIdx = 9; weightIdx < SEED_WEIGHT; ++weightIdx) {
        const uint32_t reducedClass = static_cast<uint32_t>(reducedClasses[weightIdx]);
        seedKey = seedKey * 11ULL + static_cast<uint64_t>(reducedClass);
        distinctClassMask |= (1u << reducedClass);
        classNibbleCounts += (1ULL << (reducedClass * 4u));
    }

    // Because max count per nibble is SEED_WEIGHT (12), adding 1 yields >= 8 (bit 3 set) iff count >= 7,
    // with zero carry into adjacent nibbles (12 + 1 = 13 <= 15).
    static_assert(MAX_SINGLE_CLASS_COUNT == 6ULL && SEED_WEIGHT <= 14, "SWAR nibble cap assumes max count 6 and weight <= 14");
    constexpr uint64_t NIBBLE_ONES_11 = 0x0000011111111111ULL;
    constexpr uint64_t NIBBLE_MSB_11  = 0x0000088888888888ULL;
    if (((classNibbleCounts + NIBBLE_ONES_11) & NIBBLE_MSB_11) != 0ULL) {
        return false;
    }
    if (popcount32(distinctClassMask) < MIN_DISTINCT_CLASSES) {
        return false;
    }

    outPermuted42 = bijectiveHash42(seedKey);
    return true;
}

// Extract and validate a weight-12 spaced seed from a pre-converted reduced-alphabet window starting at offset 0.
template <int ShapeIdx>
MARV_HD bool extractSeedFromReduced(const uint8_t* reducedWindow, uint64_t& outPermuted42) noexcept {
    static_assert(ShapeIdx >= 0 && ShapeIdx < NUM_SHAPES, "Invalid spaced seed shape index");

    uint8_t reducedClasses[SEED_WEIGHT];
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
    #pragma unroll
#endif
    for (int weightIdx = 0; weightIdx < SEED_WEIGHT; ++weightIdx) {
        reducedClasses[weightIdx] = reducedWindow[shapeOffset(ShapeIdx, weightIdx)];
    }
    return encodeSeedFromReducedClasses(reducedClasses, outPermuted42);
}

// Extract and validate a weight-12 spaced seed directly from an amino acid sequence at [pos .. pos + span - 1].
template <int ShapeIdx>
MARV_HD bool extractSeedFromSequence(
    const uint8_t* sequence,
    int pos,
    const uint8_t* aaToReduced11Lut,
    uint64_t& outPermuted42
) noexcept {
    static_assert(ShapeIdx >= 0 && ShapeIdx < NUM_SHAPES, "Invalid spaced seed shape index");

    uint8_t reducedClasses[SEED_WEIGHT];
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
    #pragma unroll
#endif
    for (int weightIdx = 0; weightIdx < SEED_WEIGHT; ++weightIdx) {
        reducedClasses[weightIdx] = aminoAcidToReduced11(sequence[pos + shapeOffset(ShapeIdx, weightIdx)], aaToReduced11Lut);
    }
    return encodeSeedFromReducedClasses(reducedClasses, outPermuted42);
}

// Phase 1 helper for pipelined multi-shape Bloom probing: extract seed and compute its Bloom word/mask without memory reads.
template <int ShapeIdx>
MARV_HD bool prepareShapeBloomProbe(
    const uint8_t* reducedWindow,
    int targetPos,
    int targetLen,
    uint32_t bloomWordMask,
    uint64_t& outPermuted42,
    uint32_t& outWordIdx,
    uint64_t& outBitMask
) noexcept {
    static_assert(ShapeIdx >= 0 && ShapeIdx < NUM_SHAPES, "Invalid spaced seed shape index");
    if (targetPos + shapeSpan(ShapeIdx) > targetLen) {
        return false;
    }
    if (!extractSeedFromReduced<ShapeIdx>(reducedWindow, outPermuted42)) {
        return false;
    }
    bloomAddress64(outPermuted42, bloomWordMask, outWordIdx, outBitMask);
    return true;
}

// Phase 2 helper for pipelined multi-shape Bloom probing: collapse 4 Bloom word tests into a 4-bit hit mask.
[[nodiscard]] MARV_HD uint32_t computeBloomHitMask(
    const bool valid[NUM_SHAPES],
    const uint64_t bloomWords[NUM_SHAPES],
    const uint64_t bitMasks[NUM_SHAPES]
) noexcept {
    uint32_t hitMask = 0u;
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__clang__)
    #pragma unroll
#endif
    for (int shapeIdx = 0; shapeIdx < NUM_SHAPES; ++shapeIdx) {
        if (valid[shapeIdx] && (bloomWords[shapeIdx] & bitMasks[shapeIdx]) == bitMasks[shapeIdx]) {
            hitMask |= (1u << shapeIdx);
        }
    }
    return hitMask;
}

// Runtime shape-index dispatch wrapper for host tests and non-templated call sites.
MARV_HD bool extractSeedFromSequence(
    const uint8_t* sequence,
    int pos,
    int shapeIdx,
    const uint8_t* aaToReduced11Lut,
    uint64_t& outPermuted42
) noexcept {
    switch (shapeIdx) {
        case 0: return extractSeedFromSequence<0>(sequence, pos, aaToReduced11Lut, outPermuted42);
        case 1: return extractSeedFromSequence<1>(sequence, pos, aaToReduced11Lut, outPermuted42);
        case 2: return extractSeedFromSequence<2>(sequence, pos, aaToReduced11Lut, outPermuted42);
        default: return extractSeedFromSequence<3>(sequence, pos, aaToReduced11Lut, outPermuted42);
    }
}

// Two-sided seed-anchored ungapped diagonal extension with X-drop.
// Computes the maximum-scoring ungapped local segment ending at the optimal right endpoint from
// (queryAnchor, targetAnchor) using subMat21x21[targetAA * 21 + queryAA] plus optional query composition bias.
// Soft-masked target residues (>= 20) are clamped to 20 ('X'), matching libmarv's ClampToInvalid semantics.
// Tracking minPrefixScore during the right pass eliminates re-scanning [anchor .. rightEnd] during the left pass
// while producing bit-for-bit identical scores and X-drop stopping points.
MARV_HD int extendSeedUngapped(
    const uint8_t* querySeq,
    const int8_t* queryBias, // may be nullptr
    int queryLen,
    int queryAnchor,
    const uint8_t* targetSeq,
    int targetLen,
    int targetAnchor,
    const int8_t* subMat21x21,
    int xDrop,
    int& outRightEndTargetPos
) noexcept {
    const int effectiveXDrop = (xDrop > 0) ? xDrop : 1;

    // Pass 1: extend right from (queryAnchor, targetAnchor) to locate the right endpoint maximizing score.
    int currentScore = 0;
    int bestRightScore = 0;
    int bestRightDelta = -1;
    int minPrefixScore = 0;
    int minPrefixAtBestRight = 0;
    const int maxRightSteps = (queryLen - queryAnchor < targetLen - targetAnchor)
        ? (queryLen - queryAnchor)
        : (targetLen - targetAnchor);

    for (int step = 0; step < maxRightSteps; ++step) {
        if (currentScore < minPrefixScore) {
            minPrefixScore = currentScore;
        }
        const uint8_t rawQueryAA = querySeq[queryAnchor + step];
        const uint8_t rawTargetAA = targetSeq[targetAnchor + step];
        const int queryAA = static_cast<int>(rawQueryAA < NUM_STANDARD_AA ? rawQueryAA : INVALID_AA_CODE);
        const int targetAA = static_cast<int>(rawTargetAA < NUM_STANDARD_AA ? rawTargetAA : INVALID_AA_CODE);
        const int subScore = static_cast<int>(subMat21x21[targetAA * 21 + queryAA])
                           + (queryBias ? static_cast<int>(queryBias[queryAnchor + step]) : 0);
        currentScore += subScore;
        if (currentScore > bestRightScore) {
            bestRightScore = currentScore;
            bestRightDelta = step;
            minPrefixAtBestRight = minPrefixScore;
        } else if (bestRightScore - currentScore >= effectiveXDrop) {
            break;
        }
    }

    outRightEndTargetPos = (bestRightDelta >= 0) ? (targetAnchor + bestRightDelta) : targetAnchor;

    // Pass 2: extend left from (queryAnchor - 1, targetAnchor - 1).
    // Any suffix within [anchor .. endPos] has score <= bestRightScore - minPrefixAtBestRight and cannot
    // trigger X-drop internally because Pass 1 never dropped >= effectiveXDrop prior to bestRightDelta.
    int bestTotalScore = bestRightScore - minPrefixAtBestRight;
    currentScore = bestRightScore;

    const int maxLeftSteps = (queryAnchor < targetAnchor) ? queryAnchor : targetAnchor;
    for (int step = 1; step <= maxLeftSteps; ++step) {
        const int queryIdx = queryAnchor - step;
        const int targetIdx = targetAnchor - step;
        const uint8_t rawQueryAA = querySeq[queryIdx];
        const uint8_t rawTargetAA = targetSeq[targetIdx];
        const int queryAA = static_cast<int>(rawQueryAA < NUM_STANDARD_AA ? rawQueryAA : INVALID_AA_CODE);
        const int targetAA = static_cast<int>(rawTargetAA < NUM_STANDARD_AA ? rawTargetAA : INVALID_AA_CODE);
        const int subScore = static_cast<int>(subMat21x21[targetAA * 21 + queryAA])
                           + (queryBias ? static_cast<int>(queryBias[queryIdx]) : 0);
        currentScore += subScore;
        if (currentScore > bestTotalScore) {
            bestTotalScore = currentScore;
        } else if (bestTotalScore - currentScore >= effectiveXDrop) {
            break;
        }
    }

    return bestTotalScore;
}

// Strict ordering: returns true if (scoreA, idA) is WORSE than (scoreB, idB) and should sit closer to the
// min-heap root (lower score is worse; on equal score, larger id is worse).
[[nodiscard]] MARV_HD constexpr bool isWorseHit(int32_t scoreA, uint32_t idA, int32_t scoreB, uint32_t idB) noexcept {
    if (scoreA != scoreB) {
        return scoreA < scoreB;
    }
    return idA > idB;
}

// Maintain a binary min-heap of at most topN best hits (index 0 holds the worst kept hit).
// Returns true if the heap was modified.
MARV_HD bool minHeapInsert(
    int32_t* scores,
    uint32_t* ids,
    uint32_t& count,
    uint32_t topN,
    int32_t newScore,
    uint32_t newId
) noexcept {
    if (topN == 0) {
        return false;
    }

    if (count < topN) {
        uint32_t childIdx = count++;
        scores[childIdx] = newScore;
        ids[childIdx] = newId;
        while (childIdx > 0) {
            const uint32_t parentIdx = (childIdx - 1u) >> 1;
            if (isWorseHit(scores[childIdx], ids[childIdx], scores[parentIdx], ids[parentIdx])) {
                const int32_t tmpScore = scores[parentIdx];
                scores[parentIdx] = scores[childIdx];
                scores[childIdx] = tmpScore;
                const uint32_t tmpId = ids[parentIdx];
                ids[parentIdx] = ids[childIdx];
                ids[childIdx] = tmpId;
                childIdx = parentIdx;
            } else {
                break;
            }
        }
        return true;
    }

    // Heap is full: reject immediately if the new hit does not strictly beat the worst kept hit.
    if (!isWorseHit(scores[0], ids[0], newScore, newId)) {
        return false;
    }

    scores[0] = newScore;
    ids[0] = newId;
    uint32_t parentIdx = 0;
    while (true) {
        const uint32_t leftChildIdx = (parentIdx << 1) + 1u;
        if (leftChildIdx >= topN) {
            break;
        }
        const uint32_t rightChildIdx = leftChildIdx + 1u;
        uint32_t worstChildIdx = leftChildIdx;
        if (rightChildIdx < topN
            && isWorseHit(scores[rightChildIdx], ids[rightChildIdx], scores[leftChildIdx], ids[leftChildIdx])) {
            worstChildIdx = rightChildIdx;
        }
        if (isWorseHit(scores[worstChildIdx], ids[worstChildIdx], scores[parentIdx], ids[parentIdx])) {
            const int32_t tmpScore = scores[worstChildIdx];
            scores[worstChildIdx] = scores[parentIdx];
            scores[parentIdx] = tmpScore;
            const uint32_t tmpId = ids[worstChildIdx];
            ids[worstChildIdx] = ids[parentIdx];
            ids[parentIdx] = tmpId;
            parentIdx = worstChildIdx;
        } else {
            break;
        }
    }
    return true;
}

} // namespace libmarv_seeded_core

#undef MARV_HD

#endif // LIBMARV_SEEDED_SEARCH_CORE_CUH
