#ifndef FASTSORT_H
#define FASTSORT_H
#include <algorithm>

#ifdef ENABLE_IPS4O
# include "simde/hedley.h"
# if defined(HEDLEY_GCC_VERSION) && HEDLEY_GCC_VERSION_CHECK(0,0,0) && !HEDLEY_GCC_VERSION_CHECK(5,1,0) && defined(__cplusplus)
#  define is_trivially_default_constructible has_trivial_default_constructor
# endif
# pragma GCC system_header
# include "ips4o.hpp"
# undef is_trivially_default_constructible
# define SORT_SERIAL std::sort
namespace mmseqs {
template <class It, class Comp>
inline void sortParallel(It begin, It end, Comp comp) {
    const std::ptrdiff_t n = std::distance(begin, end);
    if (n <= 2048) {
        std::sort(begin, end, comp);
        return;
    }
# ifdef OPENMP
    const int threads = static_cast<int>(std::min<std::ptrdiff_t>(ips4o::DefaultThreadPool::maxNumThreads(), n / 16384));
    if (threads >= 2) {
        ips4o::parallel::sort(begin, end, comp, threads);
        return;
    }
# endif
    ips4o::sort(begin, end, comp);
}
template <class It>
inline void sortParallel(It begin, It end) {
    sortParallel(begin, end, std::less<>());
}
}
# define SORT_PARALLEL mmseqs::sortParallel
#else
# define SORT_PARALLEL std::sort
# define SORT_SERIAL std::sort
#endif
#endif
