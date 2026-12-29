#ifndef LIBMARV_SEEDED_SEARCH_CUH
#define LIBMARV_SEEDED_SEARCH_CUH

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

#include "../marv.h"
#include "../namespace.hpp"

LIBMARV_NAMESPACE_BEGIN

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
);

LIBMARV_NAMESPACE_END

#endif // LIBMARV_SEEDED_SEARCH_CUH
