// SIMD helper
// optimze based on technolegy double, float and integer (32) SIMD instructions
// writen by Martin Steinegger

// #ifdef SIMD_H
// #error "simd.h included multiple times in the same translation unit"
// #endif

#ifndef SIMD_H
#define SIMD_H
#include <cstdlib>
#include <cstring>
#include <limits>
#include <algorithm>
#include <iostream>
#include <float.h>

#define AVX512_ALIGN_DOUBLE		64
#define AVX512_VECSIZE_DOUBLE	8
#define AVX512_ALIGN_FLOAT		64
#define AVX512_VECSIZE_FLOAT	16
#define AVX512_ALIGN_INT		64
#define AVX512_VECSIZE_INT		16

#define AVX_ALIGN_DOUBLE		32
#define AVX_VECSIZE_DOUBLE		4
#define AVX_ALIGN_FLOAT			32
#define AVX_VECSIZE_FLOAT		8
#define AVX2_ALIGN_INT			32
#define AVX2_VECSIZE_INT		8

#define SSE_ALIGN_DOUBLE		16
#define SSE_VECSIZE_DOUBLE		2
#define SSE_ALIGN_FLOAT			16
#define SSE_VECSIZE_FLOAT		4
#define SSE_ALIGN_INT			16
#define SSE_VECSIZE_INT			4

#define MAX_ALIGN_DOUBLE	AVX512_ALIGN_DOUBLE
#define MAX_VECSIZE_DOUBLE	AVX512_VECSIZE_DOUBLE
#define MAX_ALIGN_FLOAT		AVX512_ALIGN_FLOAT
#define MAX_VECSIZE_FLOAT	AVX512_VECSIZE_FLOAT
#define MAX_ALIGN_INT		AVX512_ALIGN_INT
#define MAX_VECSIZE_INT		AVX512_VECSIZE_INT

#define SIMDE_ENABLE_NATIVE_ALIASES
#include <simde/simde-features.h>

// DQ is needed for vpmovd2m (simdf32_blendv_ps), VL for the 256-bit mask helpers
#if defined(SIMDE_X86_AVX512F_NATIVE) && defined(SIMDE_X86_AVX512BW_NATIVE) \
 && defined(SIMDE_X86_AVX512DQ_NATIVE) && defined(SIMDE_X86_AVX512VL_NATIVE)
#define AVX512
#endif

#if defined(SIMDE_X86_AVX2_NATIVE) && !defined(AVX512)
#define AVX2
#endif

// P3: a translation unit may define MMSEQS_FORCE_SIMD256 (before including simd.h) to run
// at 256-bit vector width WITH AVX512VL mask features even inside an AVX512 build. Used by
// StripedSmithWaterman: 256-bit avoids the 512-bit striped-SW penalties (halved segment
// count amortizing per-column overhead, the cross-512-bit vpermt2 shift) while AVX512VL
// still provides k-register lazy-F early-exit (vpcmp->kortest) that plain AVX2 lacks.
// Safe per-TU because StripedSmithWaterman.h exposes no SIMD types across TU boundaries.
#if defined(AVX512) && defined(MMSEQS_FORCE_SIMD256)
#define SIMDE_X86_AVX512_CMPLE_H
#define SIMDE_X86_AVX512_CMPGE_H
#include <simde/x86/avx512.h>   // provides 256-bit AVX512VL mask intrinsics
#undef AVX512
#define AVX2
#define MMSEQS_AVX512VL_MASKS
#endif

#ifdef AVX512
// FIXME: Remove after updating SIMDe, headers are buggy in this versions
#define SIMDE_X86_AVX512_CMPLE_H
#define SIMDE_X86_AVX512_CMPGE_H
#include <simde/x86/avx512.h>

inline float simdf32_hmax_avx512(const __m512 buffer) {
    const __m512 shuffle1 = _mm512_shuffle_ps(buffer, buffer,(_MM_PERM_ENUM)_MM_SHUFFLE(1, 0, 3, 2));
    const __m512 max1 = _mm512_max_ps(buffer, shuffle1);
    const __m512 shuffle2 = _mm512_shuffle_ps(max1, max1, (_MM_PERM_ENUM)_MM_SHUFFLE(2, 3, 0, 1));
    const __m512 max2 = _mm512_max_ps(max1, shuffle2);
    const __m512 shuffle3 = _mm512_shuffle_f32x4(max2, max2, _MM_SHUFFLE(1, 0, 3, 2));
    const __m512 max3 = _mm512_max_ps(max2, shuffle3);
    const __m512 shuffle4 = _mm512_shuffle_f32x4(max3, max3, _MM_SHUFFLE(2, 3, 0, 1));
    const __m512 max4 = _mm512_max_ps(max3, shuffle4);
    // const __m128 max128 = _mm512_castps512_ps128(max4);
    return _mm512_cvtss_f32(max4);
}

inline uint32_t simdi32_hmax_avx512(const __m512i buffer) {
    const __m512i shuffle1 = _mm512_shuffle_epi32(buffer, (_MM_PERM_ENUM)_MM_SHUFFLE(1, 0, 3, 2));
    const __m512i max1 = _mm512_max_epi32(buffer, shuffle1);
    const __m512i shuffle2 = _mm512_shuffle_epi32(max1, (_MM_PERM_ENUM)_MM_SHUFFLE(2, 3, 0, 1));
    const __m512i max2 = _mm512_max_epi32(max1, shuffle2);
    const __m512i shuffle3 = _mm512_shuffle_i32x4(max2, max2, _MM_SHUFFLE(1, 0, 3, 2));
    const __m512i max3 = _mm512_max_epi32(max2, shuffle3);
    const __m512i shuffle4 = _mm512_shuffle_i32x4(max3, max3, _MM_SHUFFLE(2, 3, 0, 1));
    const __m512i max4 = _mm512_max_epi32(max3, shuffle4);
    return (uint32_t)_mm512_cvtsi512_si32(max4);
}

uint16_t simd_hmax16_sse(const __m128i buffer);

inline uint16_t simdi16_hmax_avx512(const __m512i buffer) {
    const __m128i abcd = _mm512_castsi512_si128(buffer);
    const uint16_t first = simd_hmax16_sse(abcd);
    const __m128i efgh = _mm512_extracti32x4_epi32(buffer, 1);
    const uint16_t second = simd_hmax16_sse(efgh);
    const uint16_t lower = std::max(first, second);

    const __m128i hijk = _mm512_extracti32x4_epi32(buffer, 2);
    const uint16_t third = simd_hmax16_sse(hijk);
    const __m128i lmno = _mm512_extracti32x4_epi32(buffer, 3);
    const uint16_t forth = simd_hmax16_sse(lmno);
    const uint16_t upper = std::max(third, forth);

    return std::max(lower, upper);
}

inline uint8_t simdi8_hmax_avx512(const __m512i buffer) {
    // https://github.com/EddyRivasLab/easel/blob/07ca83ba9ef0414dba9ce0a9331d465b5eb58f2b/esl_avx512.h#L35-L63
    // Use AVX instructions for this because AVX-512 can't extract 8-bit quantities
    // Intel has stated that there will be no performance penalty for switching between AVX-512 and AVX
    // maskz extract avoids _mm256_undefined_si256, which GCC 12 flags with -Wuninitialized
    __m256i b = _mm256_max_epu8(_mm512_maskz_extracti64x4_epi64(0xFF, buffer, 0), _mm512_maskz_extracti64x4_epi64(0xFF, buffer, 1));
    b = _mm256_max_epu8(b, _mm256_permute2x128_si256(b, b, 0x01));
    b = _mm256_max_epu8(b, _mm256_shuffle_epi32     (b,    0x4e));
    b = _mm256_max_epu8(b, _mm256_shuffle_epi32     (b,    0xb1));
    b = _mm256_max_epu8(b, _mm256_shufflelo_epi16   (b,    0xb1));
    b = _mm256_max_epu8(b, _mm256_srli_si256        (b,    1));
    return _mm256_extract_epi8(b, 0);  // epi8 is fine here. gets cast properly to uint8_t on return.
}


inline float simdf32_hadd(const __m512 buffer) {
    const __m512 shuffle1 = _mm512_shuffle_ps(buffer,buffer, (_MM_PERM_ENUM)_MM_SHUFFLE(1, 0, 3, 2));
    const __m512 max1 = _mm512_add_ps(buffer, shuffle1);
    const __m512 shuffle2 = _mm512_shuffle_ps(max1, max1, (_MM_PERM_ENUM)_MM_SHUFFLE(2, 3, 0, 1));
    const __m512 max2 = _mm512_add_ps(max1, shuffle2);
    const __m512 shuffle3 = _mm512_shuffle_f32x4(max2, max2, _MM_SHUFFLE(1, 0, 3, 2));
    const __m512 max3 = _mm512_add_ps(max2, shuffle3);
    const __m512 shuffle4 = _mm512_shuffle_f32x4(max3, max3, _MM_SHUFFLE(2, 3, 0, 1));
    const __m512 max4 = _mm512_add_ps(max3, shuffle4);
    return _mm512_cvtss_f32(max4);
}

template  <unsigned int N>
inline __m512i _mm512_shift_left(__m512i a) {
    //Only work for N <= 16
    __m512i mask = _mm512_permutex2var_epi64(_mm512_setzero_si512(), _mm512_set_epi64(13, 12, 11, 10, 9, 8, 7, 6), a);
    return _mm512_alignr_epi8(a,mask,16-N);
}

inline __m512i _mm512_shift_left4(__m512i a) {
    //Only work for N == 4
    return _mm512_alignr_epi32(a, _mm512_setzero_si512(), (64 - 4)/ 4);
}

inline __m512i _mm512_shift_left8(__m512i a) {
    //Only work for N == 8
    return _mm512_alignr_epi32(a, _mm512_setzero_si512(), (64 - 8)/ 4);
}

inline __m512i _mm512_shift_left16(__m512i a) {
    //Only work for N == 16
    return _mm512_alignr_epi32(a, _mm512_setzero_si512(), (64 - 16)/ 4);
}

inline __m512i _mm512_shift_left32(__m512i a) {
    //Only work for N == 32
    return _mm512_alignr_epi32(a, _mm512_setzero_si512(), (64 - 32)/ 4);
}

// Materialize a compare mask (k-register) into an all-ones/all-zeros vector so the
// result matches the AVX2/SSE contract (compares return vectors that callers and/or/blendv).
// _mm512_maskz_set1_* is the idiomatic single-instruction spelling: it lowers to one
// VPMOVM2{B,W,D,Q} on any AVX512(+DQ) compiler, whereas the older
// _mm512_mask_mov(setzero, mask, set1(-1)) idiom relies on the compiler recognizing a
// 3-input pattern (GCC does not always fold it, emitting an extra broadcast + merge-move).
inline __m512i simdi32_gt_avx512(__m512i a, __m512i b) {
    __mmask16 mask = _mm512_cmp_epi32_mask(a, b, _MM_CMPINT_NLE);
    return _mm512_maskz_set1_epi32(mask, -1);
}

inline __m512i simdi16_gt_avx512(__m512i a, __m512i b) {
    __mmask32 mask = _mm512_cmp_epi16_mask(a, b, _MM_CMPINT_NLE);
    return _mm512_maskz_set1_epi16(mask, -1);
}

inline __m512i simdi8_gt_avx512(__m512i a, __m512i b) {
    __mmask64 mask = _mm512_cmp_epi8_mask(a, b, _MM_CMPINT_NLE);
    return _mm512_maskz_set1_epi8(mask, -1);
}

inline __m512i simdi32_eq_avx512(__m512i a, __m512i b) {
    __mmask16 mask = _mm512_cmp_epi32_mask(a, b, _MM_CMPINT_EQ);
    return _mm512_maskz_set1_epi32(mask, -1);
}

inline __m512i simdi16_eq_avx512(__m512i a, __m512i b) {
    __mmask32 mask = _mm512_cmp_epi16_mask(a, b, _MM_CMPINT_EQ);
    return _mm512_maskz_set1_epi16(mask, -1);
}

inline __m512i simdi8_eq_avx512(__m512i a, __m512i b) {
    __mmask64 mask = _mm512_cmp_epi8_mask(a, b, _MM_CMPINT_EQ);
    return _mm512_maskz_set1_epi8(mask, -1);
}

inline __m512 simdf32_gt_avx512(__m512 a, __m512 b) {
    __mmask16 mask = _mm512_cmp_ps_mask(a, b, _CMP_GT_OS);
    return _mm512_castsi512_ps(_mm512_maskz_set1_epi32(mask, -1));
}

inline __m512d simdf64_gt_avx512(__m512d a, __m512d b) {
    __mmask8 mask = _mm512_cmp_pd_mask(a, b, _CMP_GT_OS);
    return _mm512_castsi512_pd(_mm512_maskz_set1_epi64(mask, -1));
}

inline __m512d simdf64_lt_avx512(__m512d a, __m512d b) {
    __mmask8 mask = _mm512_cmp_pd_mask(a, b, _CMP_LT_OS);
    return _mm512_castsi512_pd(_mm512_maskz_set1_epi64(mask, -1));
}

inline __m512 simdf32_eq_avx512(__m512 a, __m512 b) {
    __mmask16 mask = _mm512_cmp_ps_mask(a, b, _CMP_EQ_OS);
    return _mm512_castsi512_ps(_mm512_maskz_set1_epi32(mask, -1));
}

inline __m512 simdf32_le_avx512(__m512 a, __m512 b) {
    __mmask16 mask = _mm512_cmp_ps_mask(a, b, _CMP_LE_OQ);
    return _mm512_castsi512_ps(_mm512_maskz_set1_epi32(mask, -1));
}

// _mm512_mask_blend_ps takes a __mmask16, so turn the sign bits of m into one
static inline __mmask16 simdf32_mask_from_ps_avx512(__m512 m) {
    return _mm512_movepi32_mask(_mm512_castps_si512(m));
}

inline bool simd_any_avx512(const __m512i buffer) {
    const __m512i vZero = _mm512_setzero_si512();
    const uint64_t mask = (uint64_t) _mm512_cmpeq_epi8_mask(buffer, vZero);
    return (mask != 0xFFFFFFFFFFFFFFFFULL);
}

inline bool simd_eq_all_avx512(const __m512i a, const __m512i b) {
    const uint64_t mask = (uint64_t)_mm512_cmpeq_epi8_mask(a, b);
    return (mask == 0xFFFFFFFFFFFFFFFFULL);
}

inline __m512 simdf32_reverse_sse(const __m512 buffer) {
    return _mm512_shuffle_ps(buffer, buffer, _MM_SHUFFLE(0, 1, 2, 3));
}


// float simdf32_hmax_sse(const __m128 buffer);
// inline float simdf32_hmax_avx512(const __m512 buffer) {
//     const __m128 abcd = _mm256_extractf128_ps(buffer, 3); // highest 128 bits
//     const __m128 efgh = _mm256_extractf128_ps(buffer, 2); // second highest 128 bits
//     const __m128 ijkl = _mm256_extractf128_ps(buffer, 1); // second lowest 128 bits
//     const __m128 mnop = _mm256_extractf128_ps(buffer, 0); // lowest 128 bits
//     const float abcd_max = simdf32_hmax_sse(abcd);
//     const float efgh_max = simdf32_hmax_sse(efgh);
//     const float ijkl_max = simdf32_hmax_sse(ijkl);
//     const float mnop_max = simdf32_hmax_sse(mnop);
//     return std::max(abcd_max, efgh_max, ijkl_max, mnop_max);
// }

// double support
#ifndef SIMD_DOUBLE
#define SIMD_DOUBLE
#define ALIGN_DOUBLE        AVX512_ALIGN_DOUBLE
#define VECSIZE_DOUBLE      AVX512_VECSIZE_DOUBLE
typedef __m512d simd_double;
#define simdf64_add(x,y)    _mm512_add_pd(x,y)
#define simdf64_sub(x,y)    _mm512_sub_pd(x,y)
#define simdf64_mul(x,y)    _mm512_mul_pd(x,y)
#define simdf64_div(x,y)    _mm512_div_pd(x,y)
#define simdf64_max(x,y)    _mm512_max_pd(x,y)
#define simdf64_load(x)     _mm512_load_pd(x)
#define simdf64_store(x,y)  _mm512_store_pd(x,y)
#define simdf64_set(x)      _mm512_set1_pd(x)
#define simdf64_setzero(x)  _mm512_setzero_pd()
#define simdf64_gt(x,y)     simdf64_gt_avx512(x,y)
#define simdf64_lt(x,y)     simdf64_lt_avx512(x,y)
#define simdf64_or(x,y)     _mm512_or_pd(x,y)
#define simdf64_and(x,y)    _mm512_and_pd (x,y)
#define simdf64_andnot(x,y) _mm512_andnot_pd(x,y)
#define simdf64_xor(x,y)    _mm512_xor_pd(x,y)
#endif //SIMD_DOUBLE
// float support
#ifndef SIMD_FLOAT
#define SIMD_FLOAT
#define ALIGN_FLOAT         AVX512_ALIGN_FLOAT
#define VECSIZE_FLOAT       AVX512_VECSIZE_FLOAT
typedef __m512  simd_float;
#define simdf32_add(x,y)    _mm512_add_ps(x,y)
#define simdf32_sub(x,y)    _mm512_sub_ps(x,y)
#define simdf32_mul(x,y)    _mm512_mul_ps(x,y)
#define simdf32_div(x,y)    _mm512_div_ps(x,y)
#define simdf32_sqrt(x)     _mm512_sqrt_ps(x)
#define simdf32_rcp(x)      _mm512_rcp14_ps(x)
#define simdf32_max(x,y)    _mm512_max_ps(x,y)
#define simdf32_min(x,y)    _mm512_min_ps(x,y)
#define simdf32_load(x)     _mm512_load_ps(x)
#define simdf32_loadu(x)    _mm512_loadu_ps(x)
#define simdf32_store(x,y)  _mm512_store_ps(x,y)
#define simdf32_storeu(x,y) _mm512_storeu_ps(x,y)
#define simdf32_set(x)      _mm512_set1_ps(x)
#define simdf32_setzero(x)  _mm512_setzero_ps()
#define simdf32_gt(x,y)     simdf32_gt_avx512(x,y)
#define simdf32_eq(x,y)     simdf32_eq_avx512(x,y)
#define simdf32_lt(x,y)     simdf32_gt_avx512(y,x)
#define simdf32_le(x,y)     simdf32_le_avx512(x,y)
#define simdf32_cmp(x,y,z)  _mm512_castsi512_ps(_mm512_maskz_set1_epi32(_mm512_cmp_ps_mask(x, y, z), -1))
#define simdf32_or(x,y)     _mm512_or_ps(x,y)
#define simdf32_and(x,y)    _mm512_and_ps(x,y)
#define simdf32_andnot(x,y) _mm512_andnot_ps(x,y)
#define simdf32_xor(x,y)    _mm512_xor_ps(x,y)
#define simdi32_i2f(x) 	    _mm512_cvtepi32_ps(x)  // convert integer to s.p. float
#define simdi_i2fcast(x)    _mm512_castsi512_ps(x)
#define simdf32_round(x)    _mm512_roundscale_ps(x, SIMDE_MM_FROUND_TO_NEAREST_INT | SIMDE_MM_FROUND_NO_EXC)
// the mask comes from the sign bits of z, which is what _mm_blendv_ps uses
#define simdf32_blendv_ps(x,y,z) _mm512_mask_blend_ps(simdf32_mask_from_ps_avx512(z), x, y)
#define simdf32_reverse(x)  _mm512_permutexvar_ps(_mm512_setr_epi32(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0), x) 
#define simdf32_movemask_ps(x) ((int)simdf32_mask_from_ps_avx512(x))
#define simdf32_broadcast_last(x) _mm512_permutexvar_ps(_mm512_set1_epi32(15), x)
#define simdf32_fmadd(x,y,z) _mm512_fmadd_ps(x,y,z)
#define simdf32_hmax(x)     simdf32_hmax_avx512(x)
#define simdf32_f2i(x) 	    _mm512_cvtps_epi32(x)  // convert s.p. float to integer
#define simdf_f2icast(x)    _mm512_castps_si512(x)
#endif //SIMD_FLOAT

// integer support 
#ifndef SIMD_INT
#define SIMD_INT
#define ALIGN_INT           AVX512_ALIGN_INT
#define VECSIZE_INT         AVX512_VECSIZE_INT
typedef __m512i simd_int;
#define simdi32_add(x,y)    _mm512_add_epi32(x,y)
#define simdi16_add(x,y)    _mm512_add_epi16(x,y)
#define simdi16_adds(x,y)   _mm512_adds_epi16(x,y)
#define simdui8_adds(x,y)   _mm512_adds_epu8(x,y)
#define simdi8_adds(x,y)    _mm512_adds_epi8(x,y)
#define simdi8_subs(x,y)    _mm512_subs_epi8(x,y)
#define simdi32_sub(x,y)    _mm512_sub_epi32(x,y)
#define simdi16_sub(x,y)    _mm512_sub_epi16(x,y)
#define simdui8_subs(x,y)   _mm512_subs_epu8(x,y)
#define simdui16_subs(x,y)  _mm512_subs_epu16(x,y)
#define simdui32_subs(x,y)  _mm512_max_epi32(_mm512_sub_epi32(x,y), _mm512_setzero_si512())
#define simdi32_mul(x,y)    _mm512_mullo_epi32(x,y)
#define simdui8_max(x,y)    _mm512_max_epu8(x,y)

#define simdi32_max(x,y)    _mm512_max_epi32(x, y)
#define simdi32_hmax(x)     simdi32_hmax_avx512(x)
#define simdi16_max(x,y)    _mm512_max_epi16(x, y)
#define simdi16_hmax(x)     simdi16_hmax_avx512(x)
#define simdi8_max(x,y)     _mm512_max_epi8(x, y)
#define simdi8_hmax(x)      simdi8_hmax_avx512(x)

#define simdi16_min(x,y)    _mm512_min_epi16(x,y)
#define simdui8_avg(x,y)    _mm512_avg_epu8(x,y)
#define simdui16_avg(x,y)   _mm512_avg_epu16(x,y)
#define simdi_load(x)       _mm512_load_si512(x)
#define simdi_loadu(x)      _mm512_loadu_si512(x)
#define simdi_streamload(x) _mm512_stream_load_si512(x)
#define simdi_store(x,y)    _mm512_store_si512(x,y)
#define simdi_storeu(x,y)   _mm512_storeu_si512(x,y)
#define simdi32_set(x)      _mm512_set1_epi32(x)
#define simdi16_set(x)      _mm512_set1_epi16(x)
#define simdi8_set(x)       _mm512_set1_epi8(x)
#define simdi32_shuffle(x,y) _mm512_shuffle_epi32(x,y)
#define simdi16_shuffle(x,y) NOT_YET_IMP(x,y) //_mm512_shuffle_epi16(x,y) does not exist
#define simdi8_shuffle(x,y) _mm512_shuffle_epi8(x,y)
#define simdi_setzero()     _mm512_setzero_si512()
#define simdi32_gt(x,y)     simdi32_gt_avx512(x, y)
#define simdi16_gt(x,y)     simdi16_gt_avx512(x, y)
#define simdi8_gt(x,y)      simdi8_gt_avx512(x, y)
#define simdi32_eq(x,y)     simdi32_eq_avx512(x, y)
#define simdi16_eq(x,y)     simdi16_eq_avx512(x, y)
#define simdi8_eq(x,y)      simdi8_eq_avx512(x, y)
#define simdi32_lt(x,y)     simdi32_gt_avx512(y, x)
#define simdi16_lt(x,y)     simdi16_gt_avx512(y, x)
#define simdi8_lt(x,y)      simdi8_gt_avx512(y, x)

#define SIMD_MOVEMASK_MAX   0xffffffffffffffffULL // 64 bytes per vector
typedef uint64_t            movemask_max_t;
#define simd_popcount(x)    __builtin_popcountll(x)
#define simd_any(x)         simd_any_avx512(x)
#define simd_eq_all(x,y)    simd_eq_all_avx512(x,y)
#define simdi_or(x,y)       _mm512_or_si512(x,y)
#define simdi_and(x,y)      _mm512_and_si512(x,y)
#define simdi_andnot(x,y)   _mm512_andnot_si512(x,y)
#define simdi_xor(x,y)      _mm512_xor_si512(x,y)
#define simdi8_shiftl(x,y)  _mm512_shift_left<(y)>(x)
//#define simdi8_shiftr(x,y)  simdi8_shift_right<y>(x)
#define simdi8_movemask(x)  _mm512_movepi8_mask(x)
#define simdi16_extract(x,y) NOT_YET_IMP()         // no 16 bit version available
#define simdi16_slli(x,y)	_mm512_slli_epi16(x,y) // shift integers in a left by y
#define simdi16_srli(x,y)	_mm512_srli_epi16(x,y) // shift integers in a right by y
#define simdi16_srai(x,y)	_mm512_srai_epi16(x,y)
#define simdi32_slli(x,y)	_mm512_slli_epi32(x,y) // shift integers in a left by y
#define simdi32_srli(x,y)	_mm512_srli_epi32(x,y) // shift integers in a right by y
#define simdi32_srai(x,y)	_mm512_srai_epi32(x,y)
#define simdi16_pack(x,y)   _mm512_packs_epi16(x,y)
#define simdi32_pack(x,y)   _mm512_packs_epi32(x,y)
#define simdi8_blend(x,y,z)   _mm512_mask_blend_epi8(_mm512_movepi8_mask(z),x,y)
// https://stackoverflow.com/questions/58303958/how-to-implement-16-and-32-bit-integer-insert-and-extract-operations-with-avx-51
#define simdi32_insert(x,y,z) _mm512_mask_set1_epi32(x, (__mmask16)(1U << (z)), y)

#endif //SIMD_INT
#endif //AVX512_SUPPORT


#ifdef AVX2
#include <simde/x86/avx2.h>
#include <simde/x86/fma.h>
// integer support  (usable with AVX2)
#ifndef SIMD_INT
#define SIMD_INT
#define ALIGN_INT           AVX2_ALIGN_INT
#define VECSIZE_INT         AVX2_VECSIZE_INT
uint32_t simd_hmax32_sse(const __m128i buffer);
uint16_t simd_hmax16_sse(const __m128i buffer);
uint8_t simd_hmax8_sse(const __m128i buffer);
bool simd_any_sse(const __m128i buffer);

static inline uint32_t simd_hmax32_avx(const __m256i buffer) {
    #if defined(MMSEQS_AVX512VL_MASKS)
        const __m256i shuffle1 = _mm256_shuffle_epi32(buffer, (_MM_PERM_ENUM)_MM_SHUFFLE(1, 0, 3, 2));
        const __m256i max1 = _mm256_max_epi32(buffer, shuffle1);
        const __m256i shuffle2 = _mm256_shuffle_epi32(max1, (_MM_PERM_ENUM)_MM_SHUFFLE(2, 3, 0, 1));
        const __m256i max2 = _mm256_max_epi32(max1, shuffle2);
        const __m256i shuffle3 = _mm256_shuffle_i32x4(max2, max2, 0b01);
        const __m256i max3 = _mm256_max_epi32(max2, shuffle3);
        return (uint32_t)_mm256_cvtsi256_si32(max3);
    #else
        const __m128i abcd = _mm256_castsi256_si128(buffer);
        const uint32_t first = simd_hmax32_sse(abcd);
        const __m128i efgh = _mm256_extracti128_si256(buffer, 1);
        const uint32_t second = simd_hmax32_sse(efgh);
        return std::max(first, second);
    #endif
}

inline uint16_t simd_hmax16_avx(const __m256i buffer) {
    const __m128i abcd = _mm256_castsi256_si128(buffer);
    const uint16_t first = simd_hmax16_sse(abcd);
    const __m128i efgh = _mm256_extracti128_si256(buffer, 1);
    const uint16_t second = simd_hmax16_sse(efgh);
    return std::max(first, second);
}

inline uint8_t simd_hmax8_avx(const __m256i buffer) {
    const __m128i abcd = _mm256_castsi256_si128(buffer);
    const uint8_t first = simd_hmax8_sse(abcd);
    const __m128i efgh = _mm256_extracti128_si256(buffer, 1);
    const uint8_t second = simd_hmax8_sse(efgh);
    return std::max(first, second);
}

inline bool simd_any_avx(const __m256i buffer) {
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    const __m128i lo = _mm256_castsi256_si128(buffer);
    const __m128i hi = _mm256_extracti128_si256(buffer, 1);
    const __m128i lo_or_hi = _mm_or_si128(lo, hi);
    return simd_any_sse(lo_or_hi);
#else
    const __m256i vZero = _mm256_set1_epi32(0);
    const __m256i vTemp = _mm256_cmpeq_epi8(buffer, vZero);
    const uint32_t mask = _mm256_movemask_epi8(vTemp);
    return (mask != 0xffffffff);
#endif
}

inline bool simd_eq_all_avx(const __m256i a, const __m256i b) {
    const __m256i vector_mask = _mm256_cmpeq_epi8(a, b);
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    const __m128i lo = _mm256_castsi256_si128(vector_mask);
    const __m128i hi = _mm256_extracti128_si256(vector_mask, 1);
    const __m128i lo_and_hi = _mm_and_si128(lo, hi);
    const uint32_t min_dword = vminvq_u32(vreinterpretq_u32_s64(lo_and_hi));
    return (min_dword == 0xffffffff);
#else
    const uint32_t bit_mask = _mm256_movemask_epi8(vector_mask);
    return (bit_mask == 0xffffffff);
#endif
}

float simdf32_hmax_sse(const __m128 buffer);

static inline float simdf32_hmax_avx(const __m256 buffer) {
    #if defined(MMSEQS_AVX512VL_MASKS)
        const __m256 shuffle1 = _mm256_shuffle_ps(buffer, buffer,(_MM_PERM_ENUM)_MM_SHUFFLE(1, 0, 3, 2));
        const __m256 max1 = _mm256_max_ps(buffer, shuffle1);
        const __m256 shuffle2 = _mm256_shuffle_ps(max1, max1, (_MM_PERM_ENUM)_MM_SHUFFLE(2, 3, 0, 1));
        const __m256 max2 = _mm256_max_ps(max1, shuffle2);
        const __m256 shuffle3 = _mm256_shuffle_f32x4(max2, max2, 0b01);
        const __m256 max3 = _mm256_max_ps(max2, shuffle3);
        // const __m128 max128 = _mm512_castps512_ps128(max4);
        return _mm256_cvtss_f32(max3);
    #else
        const __m128 lower = _mm256_castps256_ps128(buffer); // Lower 128 bits
        const __m128 upper = _mm256_extractf128_ps(buffer, 1); // Upper 128 bits
        const float lower_max = simdf32_hmax_sse(lower);
        const float upper_max = simdf32_hmax_sse(upper);
        return std::max(lower_max, upper_max);
    #endif
}
__m128 simdf32_reverse_sse(const __m128 buffer);

static inline __m256 simdf32_reverse_avx256(const __m256 buffer) {
    return _mm256_permutevar8x32_ps(buffer, _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0));
}


inline float simdf32_hadd(const __m256 x) {
    /* ( x3+x7, x2+x6, x1+x5, x0+x4 ) */
    const __m128 x128 = _mm_add_ps(_mm256_extractf128_ps(x, 1), _mm256_castps256_ps128(x));
    /* ( -, -, x1+x3+x5+x7, x0+x2+x4+x6 ) */
    const __m128 x64 = _mm_add_ps(x128, _mm_movehl_ps(x128, x128));
    /* ( -, -, -, x0+x1+x2+x3+x4+x5+x6+x7 ) */
    const __m128 x32 = _mm_add_ss(x64, _mm_shuffle_ps(x64, x64, 0x55));
    /* Conversion to float is a no-op on x86-64 */
    return _mm_cvtss_f32(x32);
}

template  <unsigned int N>
inline __m256i _mm256_shift_left(__m256i a) {
    __m256i mask = _mm256_permute2x128_si256(a, a, _MM_SHUFFLE(0,0,3,0) );
    return _mm256_alignr_epi8(a,mask,16-N);
}

static inline __m256i simdi8_shiftl_4(__m256i a) {
    #if defined(MMSEQS_AVX512VL_MASKS)
    return _mm256_alignr_epi32(a, _mm256_setzero_si256(), (32 - 4)/ 4);
    #else 
    __m256i mask = _mm256_permute2x128_si256(a, a, _MM_SHUFFLE(0,0,3,0) );
    return _mm256_alignr_epi8(a,mask,16-4);
    #endif
}

static inline __m256i simdi8_shiftl_8(__m256i a) {
    #if defined(MMSEQS_AVX512VL_MASKS)
    return _mm256_alignr_epi32(a, _mm256_setzero_si256(), (32 - 8)/ 4);
    #else 
    __m256i mask = _mm256_permute2x128_si256(a, a, _MM_SHUFFLE(0,0,3,0) );
    return _mm256_alignr_epi8(a,mask,16-8);
    #endif
}

static inline __m256i simdi8_shiftl_16(__m256i a) {
    #if defined(MMSEQS_AVX512VL_MASKS)
    return _mm256_alignr_epi32(a, _mm256_setzero_si256(), (32 - 16)/ 4);
    #else 
    __m256i mask = _mm256_permute2x128_si256(a, a, _MM_SHUFFLE(0,0,3,0) );
    return _mm256_alignr_epi8(a,mask,16-16);
    #endif
}


inline unsigned short extract_epi16(__m256i v, int pos) {
    switch(pos){
        case 0: return _mm256_extract_epi16(v, 0);
        case 1: return _mm256_extract_epi16(v, 1);
        case 2: return _mm256_extract_epi16(v, 2);
        case 3: return _mm256_extract_epi16(v, 3);
        case 4: return _mm256_extract_epi16(v, 4);
        case 5: return _mm256_extract_epi16(v, 5);
        case 6: return _mm256_extract_epi16(v, 6);
        case 7: return _mm256_extract_epi16(v, 7);
        case 8: return _mm256_extract_epi16(v, 8);
        case 9: return _mm256_extract_epi16(v, 9);
        case 10: return _mm256_extract_epi16(v, 10);
        case 11: return _mm256_extract_epi16(v, 11);
        case 12: return _mm256_extract_epi16(v, 12);
        case 13: return _mm256_extract_epi16(v, 13);
        case 14: return _mm256_extract_epi16(v, 14);
        case 15: return _mm256_extract_epi16(v, 15);
    }
    return 0;
}

typedef __m256i simd_int;
#define simdi32_add(x,y)    _mm256_add_epi32(x,y)
#define simdi16_add(x,y)    _mm256_add_epi16(x,y)
#define simdi16_adds(x,y)   _mm256_adds_epi16(x,y)
#define simdi16_sub(x,y)    _mm256_sub_epi16(x,y)
#define simdui8_adds(x,y)   _mm256_adds_epu8(x,y)
#define simdi8_adds(x,y)    _mm256_adds_epi8(x,y)
#define simdi8_subs(x,y)    _mm256_subs_epi8(x,y)
#define simdi32_sub(x,y)    _mm256_sub_epi32(x,y)
#define simdui32_subs(x,y)  _mm256_max_epi32(_mm256_sub_epi32(x,y), _mm256_setzero_si256())
#define simdui16_subs(x,y)  _mm256_subs_epu16(x,y)
#define simdui8_subs(x,y)   _mm256_subs_epu8(x,y)
#define simdi32_mul(x,y)    _mm256_mullo_epi32(x,y)
#define simdi32_max(x,y)    _mm256_max_epi32(x,y)
#define simdi16_max(x,y)    _mm256_max_epi16(x,y)
#define simdi16_min(x,y)    _mm256_min_epi16(x,y)
#define simdi32_insert(x,y,z) _mm256_insert_epi32(x,y,z)
#define simdi32_extract(x,y) _mm256_extract_epi32(x,y)
#define simdi32_hmax(x)     simd_hmax32_avx(x)
#define simdi16_hmax(x)     simd_hmax16_avx(x)
#define simdui8_max(x,y)    _mm256_max_epu8(x,y)
#define simdi8_max(x,y)     _mm256_max_epi8(x,y)
#define simdi8_hmax(x)      simd_hmax8_avx(x)
#define simd_any(x)         simd_any_avx(x)
#define simd_eq_all(x,y)    simd_eq_all_avx(x,y)
#define simdi_load(x)       _mm256_load_si256(x)
#define simdf_load(x)       _mm256_load_ps(x)
#define simdui8_avg(x,y)    _mm256_avg_epu8(x,y)
#define simdui16_avg(x,y)   _mm256_avg_epu16(x,y)
#define simdi_loadu(x)       _mm256_loadu_si256(x)
#define simdi_streamload(x) _mm256_stream_load_si256(x)
#define simdi_store(x,y)    _mm256_store_si256(x,y)
#define simdi_storeu(x,y)   _mm256_storeu_si256(x,y)
#define simdi32_set(x)      _mm256_set1_epi32(x)
#define simdi16_set(x)      _mm256_set1_epi16(x)
#define simdi8_set(x)       _mm256_set1_epi8(x)
#define simdi32_shuffle(x,y) _mm256_shuffle_epi32(x,y)
#define simdi16_shuffle(x,y) NOT_YET_IMP() //_mm256_shuffle_epi16(x,y) does not exist
#define simdi8_shuffle(x,y)  _mm256_shuffle_epi8(x,y)
#define simdi_setzero()     _mm256_setzero_si256()
#define simdi8_blend(x,y,z) _mm256_blendv_epi8(x,y,z)
#define simdi32_gt(x,y)     _mm256_cmpgt_epi32(x,y)
#define simdi8_gt(x,y)      _mm256_cmpgt_epi8(x,y)
#define simdi16_gt(x,y)     _mm256_cmpgt_epi16(x,y)
#define simdi8_eq(x,y)      _mm256_cmpeq_epi8(x,y)
#define simdi16_eq(x,y)     _mm256_cmpeq_epi16(x,y)
#define simdi32_eq(x,y)     _mm256_cmpeq_epi32(x,y)
#define simdi32_lt(x,y)     _mm256_cmpgt_epi32(y,x) // inverse
#define simdi16_lt(x,y)     _mm256_cmpgt_epi16(y,x) // inverse
#define simdi8_lt(x,y)      _mm256_cmpgt_epi8(y,x)
#define simdi_or(x,y)       _mm256_or_si256(x,y)
#define simdi_and(x,y)      _mm256_and_si256(x,y)
#define simdi_andnot(x,y)   _mm256_andnot_si256(x,y)
#define simdi_xor(x,y)      _mm256_xor_si256(x,y)
#define simdi8_shiftl(x,y)  _mm256_shift_left<(y)>(x)
//TODO fix like shift_left
#define simdi8_shiftr(x,y)  _mm256_srli_si256(x,y)
#define SIMD_MOVEMASK_MAX   0xffffffff
typedef uint32_t            movemask_max_t;
#define simd_popcount(x)    __builtin_popcount(x)
#define simdi8_movemask(x)  _mm256_movemask_epi8(x)
#define simdi16_extract(x,y) extract_epi16(x,y)
#define simdi32_pack(x,y)   _mm256_packs_epi32(x,y)
#define simdi16_pack(x,y)   _mm256_packs_epi16(x,y)
#define simdi16_slli(x,y)	_mm256_slli_epi16(x,y) // shift integers in a left by y
#define simdi16_srli(x,y)	_mm256_srli_epi16(x,y) // shift integers in a right by y
#define simdi16_srai(x,y)	_mm256_srai_epi16(x,y)
#define simdi32_slli(x,y)   _mm256_slli_epi32(x,y) // shift integers in a left by y
#define simdi32_srli(x,y)   _mm256_srli_epi32(x,y) // shift integers in a right by y
#define simdi32_srai(x,y)   _mm256_srai_epi32(x,y)
#define simdi32_i2f(x) 	    _mm256_cvtepi32_ps(x)  // convert integer to s.p. float
#define simdi_i2fcast(x)    _mm256_castsi256_ps(x)
#endif

#include <simde/x86/avx.h>
// double support (usable with AVX1)
#ifndef SIMD_DOUBLE
#define SIMD_DOUBLE
#define ALIGN_DOUBLE        AVX_ALIGN_DOUBLE
#define VECSIZE_DOUBLE      AVX_VECSIZE_DOUBLE
typedef __m256d simd_double;
#define simdf64_add(x,y)    _mm256_add_pd(x,y)
#define simdf64_sub(x,y)    _mm256_sub_pd(x,y)
#define simdf64_mul(x,y)    _mm256_mul_pd(x,y)
#define simdf64_div(x,y)    _mm256_div_pd(x,y)
#define simdf64_max(x,y)    _mm256_max_pd(x,y)
#define simdf64_load(x)     _mm256_load_pd(x)
#define simdf64_store(x,y)  _mm256_store_pd(x,y)
#define simdf64_set(x)      _mm256_set1_pd(x)
#define simdf64_setzero(x)  _mm256_setzero_pd()
#define simdf64_gt(x,y)     _mm256_cmp_pd(x,y,_CMP_GT_OS)
#define simdf64_lt(x,y)     _mm256_cmp_pd(x,y,_CMP_LT_OS)
#define simdf64_or(x,y)     _mm256_or_pd(x,y)
#define simdf64_and(x,y)    _mm256_and_pd(x,y)
#define simdf64_andnot(x,y) _mm256_andnot_pd(x,y)
#define simdf64_xor(x,y)    _mm256_xor_pd(x,y)
#endif //SIMD_DOUBLE
// float support (usable with AVX1)
#ifndef SIMD_FLOAT
#define SIMD_FLOAT
#define ALIGN_FLOAT         AVX_ALIGN_FLOAT
#define VECSIZE_FLOAT       AVX_VECSIZE_FLOAT
typedef __m256 simd_float;
#define simdf32_add(x,y)    _mm256_add_ps(x,y)
#define simdf32_sub(x,y)    _mm256_sub_ps(x,y)
#define simdf32_mul(x,y)    _mm256_mul_ps(x,y)
#define simdf32_div(x,y)    _mm256_div_ps(x,y)
#define simdf32_sqrt(x)     _mm256_sqrt_ps(x)
#define simdf32_rcp(x)      _mm256_rcp_ps(x)
#define simdf32_max(x,y)    _mm256_max_ps(x,y)
#define simdf32_min(x,y)    _mm256_min_ps(x,y)
#define simdf32_load(x)     _mm256_load_ps(x)
#define simdf32_store(x,y)  _mm256_store_ps(x,y)
#define simdf32_loadu(x)    _mm256_loadu_ps(x)
#define simdf32_storeu(x,y) _mm256_storeu_ps(x,y)
#define simdf32_set(x)      _mm256_set1_ps(x)
#define simdf32_setzero(x)  _mm256_setzero_ps()
#define simdf32_gt(x,y)     _mm256_cmp_ps(x,y,_CMP_GT_OS)
#define simdf32_eq(x,y)     _mm256_cmp_ps(x,y,_CMP_EQ_OS)
#define simdf32_lt(x,y)     _mm256_cmp_ps(x,y,_CMP_LT_OS)
#define simdf32_le(x,y)     _mm256_cmp_ps(x,y,_CMP_LE_OQ) // OQ or OS?
#define simdf32_cmp(x,y,z) _mm256_cmp_ps(x,y,z)
#define simdf32_or(x,y)     _mm256_or_ps(x,y)
#define simdf32_and(x,y)    _mm256_and_ps(x,y)
#define simdf32_andnot(x,y) _mm256_andnot_ps(x,y)
#define simdf32_xor(x,y)    _mm256_xor_ps(x,y)
#define simdf32_f2i(x) 	    _mm256_cvtps_epi32(x)  // convert s.p. float to integer
#define simdf_f2icast(x)    _mm256_castps_si256(x) // compile time cast
#define simdf32_round(x)    _mm256_round_ps(x, SIMDE_MM_FROUND_TO_NEAREST_INT | SIMDE_MM_FROUND_NO_EXC)
#define simdf32_blendv_ps(x,y,z) _mm256_blendv_ps(x,y,z)
#define simdf32_movemask_ps(x) _mm256_movemask_ps(x)
#define simdf32_hmax(x)     simdf32_hmax_avx(x)
#define simdf32_reverse(x)  simdf32_reverse_avx256(x)
#define simdf32_broadcast_last(x) _mm256_permutevar8x32_ps(x, _mm256_set1_epi32(7))
#define simdf32_fmadd(x,y,z) _mm256_fmadd_ps(x,y,z)
#endif
#endif

#include <simde/x86/sse4.1.h>
// see https://stackoverflow.com/questions/6996764/fastest-way-to-do-horizontal-sse-vector-sum-or-other-reduction
inline uint32_t simd_hmax32_sse(const __m128i buffer) {
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    return vmaxvq_u32(vreinterpretq_u32_s64(buffer));
#else
    __m128i hi64  = _mm_shuffle_epi32(buffer, _MM_SHUFFLE(1, 0, 3, 2));
    __m128i max64 = _mm_max_epi32(hi64, buffer);
    __m128i hi32  = _mm_shufflelo_epi16(max64, _MM_SHUFFLE(1, 0, 3, 2)); // Swap the low two elements
    __m128i max32 = _mm_max_epi32(max64, hi32);
    return _mm_cvtsi128_si32(max32); // SSE2 movd
#endif
}

inline uint16_t simd_hmax16_sse(const __m128i buffer) {
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    return vmaxvq_u16(vreinterpretq_u16_s64(buffer));
#else
    __m128i tmp1 = _mm_subs_epu16(_mm_set1_epi16((short)65535), buffer);
    __m128i tmp3 = _mm_minpos_epu16(tmp1);
#if SIMDE_ENDIAN_ORDER == SIMDE_ENDIAN_BIG
    return (65535 - _mm_extract_epi16(tmp3, 0));
#else
    return (65535 - _mm_cvtsi128_si32(tmp3));
#endif
#endif
}

inline uint8_t simd_hmax8_sse(const __m128i buffer) {
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    return vmaxvq_u8(vreinterpretq_u8_s64(buffer));
#else
    __m128i tmp1 = _mm_subs_epu8(_mm_set1_epi8((char)255), buffer);
    __m128i tmp2 = _mm_min_epu8(tmp1, _mm_srli_epi16(tmp1, 8));
    __m128i tmp3 = _mm_minpos_epu16(tmp2);
#if SIMDE_ENDIAN_ORDER == SIMDE_ENDIAN_BIG
    return (int8_t)(255 -(int8_t) _mm_extract_epi16(tmp3, 0));
#else
    return (int8_t)(255 -(int8_t) _mm_cvtsi128_si32(tmp3));
#endif
#endif
}

inline float simdf32_hmax_sse(const __m128 buffer) {
    __m128 temp = _mm_shuffle_ps(buffer, buffer, _MM_SHUFFLE(2, 3, 0, 1)); // Swap adjacent elements
    __m128 max1 = _mm_max_ps(buffer, temp);

    temp = _mm_shuffle_ps(max1, max1, _MM_SHUFFLE(1, 0, 3, 2)); // Compare across the remaining pairs
    __m128 max2 = _mm_max_ps(max1, temp);

    return _mm_cvtss_f32(max2);
}

inline bool simd_any_sse(const __m128i buffer) {
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    const uint32_t non_zero = vmaxvq_u32(vreinterpretq_u32_s64(buffer));
    return static_cast<bool>(non_zero);
#else
    const __m128i vZero = _mm_set1_epi32(0);
    const __m128i vTemp = _mm_cmpeq_epi8(buffer, vZero);
    const uint32_t mask = _mm_movemask_epi8(vTemp);
    return (mask != 0xffff);
#endif
}

inline bool simd_eq_all_sse(const __m128i a, const __m128i b) {
    const __m128i vector_mask = _mm_cmpeq_epi8(a, b);
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    const uint32_t min_dword = vminvq_u32(vreinterpretq_u32_s64(vector_mask));
    return (min_dword == 0xffffffff);
#else
    const uint32_t bit_mask = _mm_movemask_epi8(vector_mask);
    return (bit_mask == 0xffff);
#endif
}

inline __m128 simdf32_reverse_sse(const __m128 buffer) {
    return _mm_shuffle_ps(buffer, buffer, _MM_SHUFFLE(0, 1, 2, 3));
}

// see https://stackoverflow.com/questions/6996764/fastest-way-to-do-horizontal-sse-vector-sum-or-other-reduction
inline float simdf32_hadd(const __m128 v) {
    __m128 shuf = _mm_movehdup_ps(v);        // broadcast elements 3,1 to 2,0
    __m128 sums = _mm_add_ps(v, shuf);
    shuf        = _mm_movehl_ps(shuf, sums); // high half -> low half
    sums        = _mm_add_ss(sums, shuf);
    return        _mm_cvtss_f32(sums);
}

// double support
#ifndef SIMD_DOUBLE
#define SIMD_DOUBLE
#define ALIGN_DOUBLE        SSE_ALIGN_DOUBLE
#define VECSIZE_DOUBLE      SSE_VECSIZE_DOUBLE
typedef __m128d simd_double;
#define simdf64_add(x,y)    _mm_add_pd(x,y)
#define simdf64_sub(x,y)    _mm_sub_pd(x,y)
#define simdf64_mul(x,y)    _mm_mul_pd(x,y)
#define simdf64_div(x,y)    _mm_div_pd(x,y)
#define simdf64_max(x,y)    _mm_max_pd(x,y)
#define simdf64_load(x)     _mm_load_pd(x)
#define simdf64_store(x,y)  _mm_store_pd(x,y)
#define simdf64_set(x)      _mm_set1_pd(x)
#define simdf64_setzero(x)  _mm_setzero_pd()
#define simdf64_gt(x,y)     _mm_cmpgt_pd(x,y)
#define simdf64_lt(x,y)     _mm_cmplt_pd(x,y)
#define simdf64_or(x,y)     _mm_or_pd(x,y)
#define simdf64_and(x,y)    _mm_and_pd(x,y)
#define simdf64_andnot(x,y) _mm_andnot_pd(x,y)
#define simdf64_xor(x,y)    _mm_xor_pd(x,y)
#endif //SIMD_DOUBLE

// float support
#ifndef SIMD_FLOAT
#define SIMD_FLOAT
#define ALIGN_FLOAT         SSE_ALIGN_FLOAT
#define VECSIZE_FLOAT       SSE_VECSIZE_FLOAT
typedef __m128  simd_float;
#define simdf32_add(x,y)    _mm_add_ps(x,y)
#define simdf32_sub(x,y)    _mm_sub_ps(x,y)
#define simdf32_mul(x,y)    _mm_mul_ps(x,y)
#define simdf32_div(x,y)    _mm_div_ps(x,y)
#define simdf32_rcp(x)      _mm_rcp_ps(x)
#define simdf32_max(x,y)    _mm_max_ps(x,y)
#define simdf32_min(x,y)    _mm_min_ps(x,y)
#define simdf32_load(x)     _mm_load_ps(x)
#define simdf32_store(x,y)  _mm_store_ps(x,y)
#define simdf32_loadu(x)    _mm_loadu_ps(x)
#define simdf32_storeu(x,y) _mm_storeu_ps(x,y)
#define simdf32_set(x)      _mm_set1_ps(x)
#define simdf32_setzero(x)  _mm_setzero_ps()
#define simdf32_gt(x,y)     _mm_cmpgt_ps(x,y)
#define simdf32_eq(x,y)     _mm_cmpeq_ps(x,y)
#define simdf32_lt(x,y)     _mm_cmplt_ps(x,y)
#define simdf32_le(x,y)     _mm_cmple_ps(x,y)
#define simdf32_cmp(x,y,z)  _mm_cmpunord_ps(x,y)
#define simdf32_or(x,y)     _mm_or_ps(x,y)
#define simdf32_and(x,y)    _mm_and_ps(x,y)
#define simdf32_andnot(x,y) _mm_andnot_ps(x,y)
#define simdf32_xor(x,y)    _mm_xor_ps(x,y)
#define simdf32_f2i(x) 	    _mm_cvtps_epi32(x)  // convert s.p. float to integer
#define simdf_f2icast(x)    _mm_castps_si128(x) // compile time cast
#define simdf32_round(x)    _mm_round_ps(x, SIMDE_MM_FROUND_TO_NEAREST_INT | SIMDE_MM_FROUND_NO_EXC) // SSE4.1
#define simdf32_blendv_ps(x,y,z) _mm_blendv_ps(x,y,z)
#define simdf32_movemask_ps(x) _mm_movemask_ps(x)
#define simdf32_hmax(x)    simdf32_hmax_sse(x)
#define simdf32_reverse(x) simdf32_reverse_sse(x) //_mm_shuffle_ps(x, x, _MM_SHUFFLE(0, 1, 2, 3))
#define simdf32_broadcast_last(x) _mm_shuffle_ps(x, x, 0xFF)
#define simdf32_fmadd(x,y,z) _mm_add_ps(_mm_mul_ps(x,y),z)
#endif //SIMD_FLOAT

// integer support
#ifndef SIMD_INT
#define SIMD_INT
inline unsigned short extract_epi16(__m128i v, int pos) {
    switch(pos){
        case 0: return _mm_extract_epi16(v, 0);
        case 1: return _mm_extract_epi16(v, 1);
        case 2: return _mm_extract_epi16(v, 2);
        case 3: return _mm_extract_epi16(v, 3);
        case 4: return _mm_extract_epi16(v, 4);
        case 5: return _mm_extract_epi16(v, 5);
        case 6: return _mm_extract_epi16(v, 6);
        case 7: return _mm_extract_epi16(v, 7);
    }
    return 0;
}
#define ALIGN_INT           SSE_ALIGN_INT
#define VECSIZE_INT         SSE_VECSIZE_INT
typedef __m128i simd_int;
#define simdi32_add(x,y)    _mm_add_epi32(x,y)
#define simdi16_add(x,y)    _mm_add_epi16(x,y)
#define simdi16_sub(x,y)    _mm_sub_epi16(x,y)

#define simdi16_adds(x,y)   _mm_adds_epi16(x,y)
#define simdui8_adds(x,y)   _mm_adds_epu8(x,y)
#define simdi8_adds(x,y)    _mm_adds_epi8(x,y)
#define simdi8_subs(x,y)    _mm_subs_epi8(x,y)
#define simdi32_sub(x,y)    _mm_sub_epi32(x,y)
#define simdui32_subs(x,y)  _mm_max_epi32(_mm_sub_epi32(x,y), _mm_setzero_si128())
#define simdui16_subs(x,y)  _mm_subs_epu16(x,y)
#define simdui8_subs(x,y)   _mm_subs_epu8(x,y)
#define simdi32_mul(x,y)    _mm_mullo_epi32(x,y) // SSE4.1
#define simdi32_max(x,y)    _mm_max_epi32(x,y) // SSE4.1
#define simdi16_max(x,y)    _mm_max_epi16(x,y)
#define simdi16_min(x,y)    _mm_min_epi16(x,y)
#define simdi32_insert(x,y,z) _mm_insert_epi32(x,y,z)
#define simdi32_extract(x,y) _mm_extract_epi32(x,y)
#define simdi32_hmax(x)     simd_hmax32_sse(x)
#define simdi16_hmax(x)     simd_hmax16_sse(x)
#define simdui8_max(x,y)    _mm_max_epu8(x,y)
#define simdi8_max(x,y)     _mm_max_epi8(x,y) // SSE4.1
#define simdi8_hmax(x)      simd_hmax8_sse(x)
#define simd_any(x)         simd_any_sse(x)
#define simd_eq_all(x,y)    simd_eq_all_sse(x,y)
#define simdui8_avg(x,y)    _mm_avg_epu8(x,y)
#define simdui16_avg(x,y)   _mm_avg_epu16(x,y)
#define simdi_load(x)       _mm_load_si128(x)
#define simdi_loadu(x)      _mm_loadu_si128(x)
#define simdi_streamload(x) _mm_stream_load_si128(x)
#define simdi_storeu(x,y)   _mm_storeu_si128(x,y)
#define simdi_store(x,y)    _mm_store_si128(x,y)
#define simdi32_set(x)      _mm_set1_epi32(x)
#define simdi16_set(x)      _mm_set1_epi16(x)
#define simdi8_set(x)       _mm_set1_epi8(x)
#define simdi32_shuffle(x,y) _mm_shuffle_epi32(x,y)
#define simdi16_shuffle(x,y) _mm_shuffle_epi16(x,y)
#define simdi8_shuffle(x,y)  _mm_shuffle_epi8(x,y)
#define simdi_setzero()     _mm_setzero_si128()
#define simdi8_blend(x,y,z) _mm_blendv_epi8(x,y,z)
#define simdi32_gt(x,y)     _mm_cmpgt_epi32(x,y)
#define simdi8_gt(x,y)      _mm_cmpgt_epi8(x,y)
#define simdi32_eq(x,y)     _mm_cmpeq_epi32(x,y)
#define simdi16_eq(x,y)     _mm_cmpeq_epi16(x,y)
#define simdi8_eq(x,y)      _mm_cmpeq_epi8(x,y)
#define simdi32_lt(x,y)     _mm_cmplt_epi32(x,y)
#define simdi16_lt(x,y)     _mm_cmplt_epi16(x,y)
#define simdi8_lt(x,y)      _mm_cmplt_epi8(x,y)
#define simdi16_gt(x,y)     _mm_cmpgt_epi16(x,y)
#define simdi_or(x,y)       _mm_or_si128(x,y)
#define simdi_and(x,y)      _mm_and_si128(x,y)
#define simdi_andnot(x,y)   _mm_andnot_si128(x,y)
#define simdi_xor(x,y)      _mm_xor_si128(x,y)
#define simdi8_shiftl(x,y)  _mm_slli_si128(x,y)
#define simdi8_shiftr(x,y)  _mm_srli_si128(x,y)
#define SIMD_MOVEMASK_MAX   0xffff
typedef uint32_t            movemask_max_t;
#define simd_popcount(x)    __builtin_popcount(x)
#define simdi8_movemask(x)  _mm_movemask_epi8(x)
#define simdi16_extract(x,y) extract_epi16(x,y)
#define simdi32_pack(x,y)   _mm_packs_epi32(x,y)
#define simdi16_pack(x,y)   _mm_packs_epi16(x,y)
#define simdi16_slli(x,y)	_mm_slli_epi16(x,y) // shift integers in a left by y
#define simdi16_srli(x,y)	_mm_srli_epi16(x,y) // shift integers in a right by y
#define simdi16_srai(x,y)	_mm_srai_epi16(x,y)
#define simdi32_slli(x,y)	_mm_slli_epi32(x,y) // shift integers in a left by y
#define simdi32_srli(x,y)	_mm_srli_epi32(x,y) // shift integers in a right by y
#define simdi32_srai(x,y)   _mm_srai_epi32(x,y)
#define simdi32_i2f(x) 	    _mm_cvtepi32_ps(x)  // convert integer to s.p. float
#define simdi_i2fcast(x)    _mm_castsi128_ps(x)
#endif //SIMD_INT

// ---------------------------------------------------------------------------
// Fused compare + reduce-to-bool helpers.
// These express "is any/all lane comparison true" as a single boolean, used by
// the Striped-Smith-Waterman lazy-F early-exit and per-column change tests.
// On AVX512 the comparison stays in a k-register (compare -> scalar test on the
// mask), avoiding the compare -> all-ones vector -> movemask round-trip that the
// generic simd_any(simdiX_gt(..)) / simdi8_movemask(simdiX_gt(..)) idiom incurs.
// On AVX2/SSE they expand to exactly the previous idiom (unchanged codegen).
// ---------------------------------------------------------------------------
static inline bool simdi16_gt_any(const simd_int a, const simd_int b) {
#if defined(AVX512)
    return _mm512_cmp_epi16_mask(a, b, _MM_CMPINT_NLE) != 0;
#elif defined(MMSEQS_AVX512VL_MASKS)   // P3: 256-bit width, AVX512VL k-register test
    return _mm256_cmp_epi16_mask(a, b, _MM_CMPINT_NLE) != 0;
#else
    return simd_any(simdi16_gt(a, b));
#endif
}

static inline bool simdi32_gt_any(const simd_int a, const simd_int b) {
#if defined(AVX512)
    return _mm512_cmp_epi32_mask(a, b, _MM_CMPINT_NLE) != 0;
#elif defined(MMSEQS_AVX512VL_MASKS)
    return _mm256_cmp_epi32_mask(a, b, _MM_CMPINT_NLE) != 0;
#else
    return simdi8_movemask(simdi32_gt(a, b)) != 0;
#endif
}

static inline bool simdi32_eq_all(const simd_int a, const simd_int b) {
#if defined(AVX512)
    return _mm512_cmp_epi32_mask(a, b, _MM_CMPINT_EQ) == 0xFFFF;
#elif defined(MMSEQS_AVX512VL_MASKS)   // 8 int32 lanes -> __mmask8 all-set = 0xFF
    return _mm256_cmp_epi32_mask(a, b, _MM_CMPINT_EQ) == 0xFF;
#else
    return (movemask_max_t) simdi8_movemask(simdi32_eq(a, b)) == SIMD_MOVEMASK_MAX;
#endif
}

// Count lanes equal to 0xFF (-1) in a byte-comparison mask (every byte must be 0x00 or 0xFF).
// Avoids expensive NEON movemask emulation on ARM64 (both 128-bit and forced-AVX2 256-bit modes).
static inline int simdi8_mask_popcount(const simd_int mask) {
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
#if defined(AVX2)
    const simde__m256i_private p = simde__m256i_to_private(mask);
    return -static_cast<int>(vaddvq_s8(vaddq_s8(p.m128i_private[0].neon_i8, p.m128i_private[1].neon_i8)));
#else
    const simde__m128i_private p = simde__m128i_to_private(mask);
    return static_cast<int>(vaddvq_u8(vshrq_n_u8(p.neon_u8, 7)));
#endif
#else
    return simd_popcount(static_cast<movemask_max_t>(simdi8_movemask(mask)));
#endif
}

// Count equal byte lanes between a and b, staying in k-registers on AVX-512.
static inline int simdi8_eq_popcount(const simd_int a, const simd_int b) {
#if defined(AVX512)
    return simd_popcount(static_cast<uint64_t>(_mm512_cmpeq_epi8_mask(a, b)));
#else
    return simdi8_mask_popcount(simdi8_eq(a, b));
#endif
}

// 4-way 128-bit open-addressed duplicate detector for 31-bit entries (bit 31 must be 0).
// Slot encoding: 0 = empty, key = seen once, (key | 0x80000000u) = emitted.
// Returns 1 iff `entry` should be emitted (2nd occurrence of a non-zero low-16b diag, or 1st diag == 0).
// `ht` must be 16-byte aligned with power-of-2 bucket count (`bucketMask + 1`) and `hashShift = 32 - log2(buckets)`.
static inline uint32_t simdi32_dedup4_128(
        uint32_t *ht, uint32_t bucketMask, uint32_t hashShift, uint32_t entry) {
    uint32_t bIdx = (entry * 2654435761u) >> hashShift;
    const uint32_t isDiag0 = (uint32_t)((entry & 0xFFFFu) == 0);
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
    const uint32x4_t vZero  = vdupq_n_u32(0u);
    const uint32x4_t vOne   = vdupq_n_u32(1u);
    const uint32x4_t vTwo   = vdupq_n_u32(2u);
    const uint32x4_t vMsb   = vdupq_n_u32(0x80000000u);
    const uint32x4_t vEntry = vdupq_n_u32(entry);
    for (;;) {
        uint32_t *slotPtr          = ht + ((size_t)bIdx << 2);
        const uint32x4_t b         = vld1q_u32(slotPtr);
        const uint32x4_t eqZero    = vceqzq_u32(b);
        // Mask out empty slots so entry == 0 (localId=0, diag=0) never matches empty slots.
        const uint32x4_t eqKey     = vbicq_u32(vceqq_u32(vbicq_u32(b, vMsb), vEntry), eqZero);
        // Slots fill left-to-right (eqZero is a suffix), so vext shifts eqZero right to isolate its first lane.
        const uint32x4_t firstZero = vbicq_u32(eqZero, vextq_u32(vZero, eqZero, 3));
        const uint32x4_t stVec     = vbslq_u32(
            eqKey, vorrq_u32(vandq_u32(b, vMsb), vOne), vandq_u32(firstZero, vTwo));
        const uint32_t status = vaddvq_u32(stVec);
        if (__builtin_expect(status != 0, 1)) {
            const uint32_t matched        = status & 1u;
            const uint32_t alreadyEmitted = status >> 31;
            const uint32_t seenOrDiag0    = matched | isDiag0;
            const uint32x4_t sel          = vbslq_u32(vdupq_n_u32(0u - matched), eqKey, firstZero);
            vst1q_u32(slotPtr, vbslq_u32(sel, vdupq_n_u32(entry | (seenOrDiag0 << 31)), b));
            return seenOrDiag0 & (alreadyEmitted ^ 1u);
        }
        bIdx = (bIdx + 1u) & bucketMask;
    }
#else
    const __m128i vZero     = _mm_setzero_si128();
    const __m128i vMask7FFF = _mm_set1_epi32(0x7FFFFFFF);
    const __m128i vEntry    = _mm_set1_epi32((int)entry);
    for (;;) {
        uint32_t *slotPtr        = ht + ((size_t)bIdx << 2);
        const __m128i b          = _mm_load_si128((const __m128i *)slotPtr);
        const __m128i eqZero     = _mm_cmpeq_epi32(b, vZero);
        const __m128i eqKey      = _mm_andnot_si128(eqZero, _mm_cmpeq_epi32(_mm_and_si128(b, vMask7FFF), vEntry));
        const unsigned int zMask = (unsigned int)_mm_movemask_ps(_mm_castsi128_ps(eqZero));
        const unsigned int kMask = (unsigned int)_mm_movemask_ps(_mm_castsi128_ps(eqKey));
        if (__builtin_expect((zMask | kMask) != 0, 1)) {
            const uint32_t matched        = (uint32_t)(kMask != 0);
            const uint32_t lane           = (uint32_t)__builtin_ctz(matched ? kMask : zMask);
            const uint32_t alreadyEmitted = slotPtr[lane] >> 31;
            const uint32_t seenOrDiag0    = matched | isDiag0;
            slotPtr[lane]                 = entry | (seenOrDiag0 << 31);
            return seenOrDiag0 & (alreadyEmitted ^ 1u);
        }
        bIdx = (bIdx + 1u) & bucketMask;
    }
#endif
}

// lanes moved up by N, zeros into the lowest N lanes
template <int N>
static inline simd_float simdf32_shiftl_lanes(const simd_float a) {
#if defined(AVX512)
    return _mm512_castsi512_ps(_mm512_alignr_epi32(_mm512_castps_si512(a), _mm512_setzero_si512(), 16 - N));
#elif defined(MMSEQS_AVX512VL_MASKS)
    return _mm256_castsi256_ps(_mm256_alignr_epi32(_mm256_castps_si256(a), _mm256_setzero_si256(), 8 - N));
#else
    return simdi_i2fcast(simdi8_shiftl(simdf_f2icast(a), 4 * N));
#endif
}

// lanes holding whole numbers in [0, 127] as VECSIZE_FLOAT bytes
static inline void simdf32_storeu_u8(uint8_t *dst, const simd_float a) {
#if defined(AVX512)
    // maskz conversions avoid _mm_undefined_si128, which GCC 12.2 flags with -Wmaybe-uninitialized
    _mm_storeu_si128((__m128i *)dst, _mm512_maskz_cvtepi32_epi8(0xFFFF, _mm512_cvttps_epi32(a)));
#elif defined(MMSEQS_AVX512VL_MASKS)
    _mm_storel_epi64((__m128i *)dst, _mm256_maskz_cvtepi32_epi8(0xFF, _mm256_cvttps_epi32(a)));
#elif defined(AVX2)
    const __m256i w = _mm256_cvttps_epi32(a);
    const __m128i h = _mm_packs_epi32(_mm256_castsi256_si128(w), _mm256_extracti128_si256(w, 1));
    _mm_storel_epi64((__m128i *)dst, _mm_packus_epi16(h, h));
#else
    const __m128i w = _mm_cvttps_epi32(a);
    const __m128i h = _mm_packs_epi32(w, w);
    const int32_t b = _mm_cvtsi128_si32(_mm_packus_epi16(h, h));
    memcpy(dst, &b, sizeof(b));
#endif
}

// sum of the lanes in double and in lane order
static inline double simdf32_hadd_double(const simd_float a) {
    float t[VECSIZE_FLOAT];
    simdf32_storeu(t, a);
    double s = 0;
    for (int k = 0; k < VECSIZE_FLOAT; ++k) {
        s += t[k];
    }
    return s;
}

// keeps a product from being fused with a following addition (x86 only)
static inline simd_float simdf32_no_contract(simd_float a) {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    __asm__("" : "+v"(a));
#endif
    return a;
}

// flush-to-zero and denormals-are-zero while the object lives (x86 only)
struct SimdFlushDenormals {
#if defined(SIMDE_X86_SSE_NATIVE)
    unsigned int csr;
    SimdFlushDenormals() : csr(_mm_getcsr()) { _mm_setcsr(csr | 0x8040u); }
    ~SimdFlushDenormals() { _mm_setcsr(csr); }
#else
    SimdFlushDenormals() {}
#endif
};

inline void *mem_align(size_t boundary, size_t size) {
    void *pointer;
    if (posix_memalign(&pointer, boundary, size) != 0) {
#define MEM_ALIGN_ERROR "mem_align could not allocate memory.\n"
        fwrite(MEM_ALIGN_ERROR, sizeof(MEM_ALIGN_ERROR), 1, stderr);
#undef MEM_ALIGN_ERROR
        exit(3);
    }
    return pointer;
}
#ifdef SIMD_FLOAT
inline simd_float * malloc_simd_float(const size_t size) {
    return (simd_float *) mem_align(ALIGN_FLOAT, size);
}
#endif
#ifdef SIMD_DOUBLE
inline simd_double * malloc_simd_double(const size_t size) {
    return (simd_double *) mem_align(ALIGN_DOUBLE, size);
}
#endif
#ifdef SIMD_INT
inline simd_int * malloc_simd_int(const size_t size) {
    return (simd_int *) mem_align(ALIGN_INT, size);
}
#endif

template <typename T>
T** malloc_matrix(int dim1, int dim2) {
#define ICEIL(x_int, fac_int) ((x_int + fac_int - 1) / fac_int) * fac_int
    // Compute mem sizes rounded up to nearest multiple of ALIGN_FLOAT
    size_t size_pointer_array = ICEIL(dim1*sizeof(T*), ALIGN_FLOAT);
    size_t dim2_padded = ICEIL(dim2*sizeof(T), ALIGN_FLOAT)/sizeof(T);

    T** matrix = (T**) mem_align( ALIGN_FLOAT, size_pointer_array + dim1*dim2_padded*sizeof(T) );
    if (matrix == NULL)
        return matrix;

    T* ptr = (T*) (matrix + (size_pointer_array/sizeof(T*)) );
    for (int i=0; i<dim1; ++i) {
        matrix[i] = ptr;
        ptr += dim2_padded;
    }
#undef ICEIL
    return matrix;
}


inline simd_float simdf32_fpow2(simd_float X) {

    simd_int* xPtr = (simd_int*) &X;    // store address of float as pointer to int

    const simd_float CONST32_05f       = simdf32_set(0.5f); // Initialize a vector (4x32) with 0.5f
    // (3 << 22) --> Initialize a large integer vector (shift left)
    const simd_int CONST32_3i          = simdi32_set(3);
    const simd_int CONST32_3shift22    = simdi32_slli(CONST32_3i, 22);
    const simd_float CONST32_1f        = simdf32_set(1.0f);
    const simd_float CONST32_FLTMAXEXP = simdf32_set(FLT_MAX_EXP);
    const simd_float CONST32_FLTMAX    = simdf32_set(FLT_MAX);
    const simd_float CONST32_FLTMINEXP = simdf32_set(FLT_MIN_EXP);
    // fifth order
    const simd_float CONST32_A = simdf32_set(0.00187682f);
    const simd_float CONST32_B = simdf32_set(0.00898898f);
    const simd_float CONST32_C = simdf32_set(0.0558282f);
    const simd_float CONST32_D = simdf32_set(0.240153f);
    const simd_float CONST32_E = simdf32_set(0.693153f);

    simd_float tx;
    simd_int lx;
    simd_float dx;
    simd_float result    = simdf32_set(0.0f);
    simd_float maskedMax = simdf32_set(0.0f);
    simd_float maskedMin = simdf32_set(0.0f);

    // Check wheter one of the values is bigger or smaller than FLT_MIN_EXP or FLT_MAX_EXP
    // The correct FLT_MAX_EXP value is written to the right place
    maskedMax = simdf32_gt(X, CONST32_FLTMAXEXP);
    maskedMin = simdf32_gt(X, CONST32_FLTMINEXP);
    maskedMin = simdf32_xor(maskedMin, maskedMax);
    // If a value is bigger than FLT_MAX_EXP --> replace the later result with FLTMAX
    maskedMax = simdf32_and(CONST32_FLTMAX, simdf32_gt(X, CONST32_FLTMAXEXP));

    tx = simdf32_add((simd_float ) CONST32_3shift22, simdf32_sub(X, CONST32_05f)); // temporary value for truncation: x-0.5 is added to a large integer (3<<22),
    // 3<<22 = (1.1bin)*2^23 = (1.1bin)*2^(150-127),
    // which, in internal bits, is written 0x4b400000 (since 10010110bin = 150)

    lx = simdf32_f2i(tx);                                       // integer value of x

    dx = simdf32_sub(X, simdi32_i2f(lx));                       // float remainder of x

    //   x = 1.0f + dx*(0.693153f             // polynomial apporoximation of 2^x for x in the range [0, 1]
    //            + dx*(0.240153f             // Gives relative deviation < 2.3E-7
    //            + dx*(0.0558282f            // Speed: 2.3E-8s
    //            + dx*(0.00898898f
    //            + dx* 0.00187682f ))));
    X = simdf32_mul(dx, CONST32_A);
    X = simdf32_add(CONST32_B, X);  // add constant B
    X = simdf32_mul(dx, X);
    X = simdf32_add(CONST32_C, X);  // add constant C
    X = simdf32_mul(dx, X);
    X = simdf32_add(CONST32_D, X);  // add constant D
    X = simdf32_mul(dx, X);
    X = simdf32_add(CONST32_E, X);  // add constant E
    X = simdf32_mul(dx, X);
    X = simdf32_add(X, CONST32_1f); // add 1.0f

    simd_int lxExp = simdi32_slli(lx, 23); // add integer power of 2 to exponent

    *xPtr = simdi32_add(*xPtr, lxExp); // add integer power of 2 to exponent

    // Add all Values that are greater than min and less than max
    result = simdf32_and(maskedMin, X);
    // Add MAX_FLT values where entry values were > FLT_MAX_EXP
    result = simdf32_or(result, maskedMax);

    return result;
}

static inline simd_float polynomial_5 (simd_float x, simd_float c0, simd_float c1, simd_float c2, simd_float c3, simd_float c4, simd_float c5) {
    simd_float x2 = simdf32_mul(x, x);
    simd_float x4 = simdf32_mul(x2, x2);
    return simdf32_fmadd(simdf32_fmadd(c3, x, c2), x2, simdf32_fmadd(simdf32_fmadd(c5, x, c4), x4, simdf32_fmadd(c1, x, c0)));
}

static inline simd_float polynomial_8(simd_float x, simd_float c0, simd_float c1, simd_float c2, simd_float c3, simd_float c4, simd_float c5, simd_float c6, simd_float c7, simd_float c8) {
    simd_float x2 = simdf32_mul(x, x);
    simd_float x4 = simdf32_mul(x2, x2);
    simd_float x8 = simdf32_mul(x4, x4);

    return simdf32_fmadd(simdf32_fmadd(simdf32_fmadd(c7, x, c6), x2, simdf32_fmadd(c5, x, c4)), x4,
        simdf32_fmadd(simdf32_fmadd(c3, x, c2), x2, simdf32_fmadd(c1, x, c0) + simdf32_mul(x8, c8)));
}

static inline simd_float simdf32_pow2n(simd_float n) {
    simd_float a = simdf32_add(n, simdf32_set(127.0f + 8388608.0f));
    simd_int b = simdf_f2icast(a);
    simd_int c = simdi32_slli(b, 23);
    return simdi_i2fcast(c);
}

static inline simd_float simdf32_abs(simd_float a) {
  #ifdef AVX512
      const __m512i mask = _mm512_set1_epi32(0x7fffffff);
      return _mm512_castsi512_ps(_mm512_and_si512(_mm512_castps_si512(a), mask));
  #else
      const simd_float mask = simdi_i2fcast(simdi32_set(0x7FFFFFFF));
      return simdf32_and(a, mask);
  #endif
}

static inline simd_int simdi32_is_finite(simd_float a) {
    simd_int t1 = simdf_f2icast(a);
    simd_int t2 = simdi32_slli(t1, 1);

    simd_int exponent_mask = simdi32_set(0xFF000000);
    simd_int t3 = simdi_and(t2, exponent_mask);

    simd_int all_ones = simdi32_set(0xFF000000);
    simd_int is_not_inf_or_nan = simdi32_eq(t3, all_ones);
    simd_int result = simdi_xor(is_not_inf_or_nan, simdi32_set(-1)); 

    return result;
}

static inline simd_float simdf32_exp(simd_float x_init) {
    const simd_float P0 = simdf32_set(1.0f / 2.0f);
    const simd_float P1 = simdf32_set(1.0f / 6.0f);
    const simd_float P2 = simdf32_set(1.0f / 24.0f);
    const simd_float P3 = simdf32_set(1.0f / 120.0f);
    const simd_float P4 = simdf32_set(1.0f / 720.0f);
    const simd_float P5 = simdf32_set(1.0f / 5040.0f);

    const simd_float negLN2_HI = simdf32_set(-0.693359375f);
    const simd_float negLN2_LO = simdf32_set(2.12194440e-4f);
    const simd_float VM_LOG2E = simdf32_set(1.44269504088896340736);

    simd_float x = x_init;
    simd_float r = simdf32_round(simdf32_mul(x_init, VM_LOG2E));
    x = simdf32_fmadd(r, negLN2_HI, x);
    x = simdf32_fmadd(r, negLN2_LO, x);
    simd_float x2 = simdf32_mul(x, x);
    simd_float z = polynomial_5(x, P0, P1, P2, P3, P4, P5);
    z = simdf32_fmadd(z, x2, x);
    simd_float n2 = simdf32_pow2n(r);
    z = simdf32_fmadd(z, n2, n2);

    #if defined(AVX512)
        //special cases
        const simd_float MAX_X = simdf32_set(87.3f);
        __mmask16 inrange = _mm512_cmp_ps_mask(simdf32_abs(x_init), MAX_X, _CMP_LT_OS);
        const simd_float InfVec = simdf32_set(std::numeric_limits<float>::infinity());
        const __mmask16 signBit = _mm512_cmp_epi32_mask(_mm512_castps_si512(x_init), _mm512_setzero_si512(), _MM_CMPINT_LT);
        __mmask16 isNan = _mm512_cmp_ps_mask(x_init, x_init, 3);
        r = _mm512_mask_blend_ps(signBit, InfVec, simdf32_set(0.0f)); // value in case of -
        z = _mm512_mask_blend_ps(inrange, r, z);     // +/- underflow
        z = _mm512_mask_blend_ps(isNan, z, x_init); // NAN goes through
    #elif defined(MMSEQS_AVX512VL_MASKS)
        //special cases
        const simd_float MAX_X = simdf32_set(87.3f);
        __mmask8 inrange = _mm256_cmp_ps_mask(simdf32_abs(x_init), MAX_X, _CMP_LT_OS);
        const simd_float InfVec = simdf32_set(std::numeric_limits<float>::infinity());
        const __mmask8 signBit = _mm256_cmp_epi32_mask(_mm256_castps_si256(x_init), _mm256_setzero_si256(), _MM_CMPINT_LT);
        __mmask8 isNan = _mm256_cmp_ps_mask(x_init, x_init, 3);
        r = _mm256_mask_blend_ps(signBit, InfVec, simdf32_set(0.0f)); // value in case of -
        z = _mm256_mask_blend_ps(inrange, r, z);     // +/- underflow
        z = _mm256_mask_blend_ps(isNan, z, x_init); // NAN goes through
    #else
        //special cases
        const simd_float MAX_X = simdf32_set(87.3f);
        simd_float inrange = simdf32_lt(simdf32_abs(x_init), MAX_X);
        const simd_float InfVec = simdf32_set(std::numeric_limits<float>::infinity());
        simd_float signBit = simdi_i2fcast(simdi32_srai(simdf_f2icast(x_init), 31));
        simd_float isNan = simdf32_cmp(x_init, x_init, 3);
        r = simdf32_blendv_ps(InfVec, simdf32_set(0.0f), signBit); // value in case of -
        z = simdf32_blendv_ps(r, z, inrange);     // +/- underflow
        z = simdf32_blendv_ps(z, x_init, isNan); // NAN goes through
    #endif
    return z;
}

#ifdef AVX512
static inline simd_float simdf32_log(simd_float x_init) {
    // Same as AVX2 but uses masked to avoid having to convert mask to vector back and forth 
    // Constants
    const simd_float LN2f_HI = simdf32_set(0.693359375f);
    const simd_float LN2f_LO = simdf32_set(-2.12194440e-4f);
    const simd_float P0LOGF  = simdf32_set(3.3333331174E-1f);
    const simd_float P1LOGF  = simdf32_set(-2.4999993993E-1f);
    const simd_float P2LOGF  = simdf32_set(2.0000714765E-1f);
    const simd_float P3LOGF  = simdf32_set(-1.6668057665E-1f);
    const simd_float P4LOGF  = simdf32_set(1.4249322787E-1f);
    const simd_float P5LOGF  = simdf32_set(-1.2420140846E-1f);
    const simd_float P6LOGF  = simdf32_set(1.1676998740E-1f);
    const simd_float P7LOGF  = simdf32_set(-1.1514610310E-1f);
    const simd_float P8LOGF  = simdf32_set(7.0376836292E-2f);
    const simd_float SQRT2_threshold   = simdf32_set(1.41421356237309504880*0.5);
    const simd_float one = simdf32_set(1.0f);

    // separate mantissa from exponent
    simd_int xi = simdf_f2icast(x_init);
    simd_int mi = simdi_or(simdi_and(xi, simdi32_set(0x007FFFFF)), simdi32_set(0x3F000000));
    simd_float m = simdi_i2fcast(mi);

    simd_int ei = simdi32_sub(simdi32_srli(simdi32_slli(xi, 1), 24), simdi32_set(0x7F));
    simd_float e = simdi32_i2f(ei);
    __mmask16 blend_mask = _mm512_cmp_ps_mask(m, SQRT2_threshold, _CMP_GT_OS);
    __mmask16 not_blend_mask = _mm512_cmp_ps_mask(m, SQRT2_threshold, _CMP_LE_OQ);
    simd_float m_2 = simdf32_add(m, m);

    m = _mm512_mask_blend_ps(not_blend_mask, m, m_2);
    m = simdf32_sub(m, one);

    simd_float e_1 = simdf32_add(e, one);
    e = _mm512_mask_blend_ps(blend_mask, e, e_1);

    simd_float res = polynomial_8(m, P0LOGF, P1LOGF, P2LOGF, P3LOGF, P4LOGF, P5LOGF, P6LOGF, P7LOGF, P8LOGF);
    simd_float m2 = simdf32_mul(m, m);
    res = simdf32_mul(res, simdf32_mul(m2, m));

    res = simdf32_fmadd(e, LN2f_LO, res);
    res = simdf32_add(res, simdf32_sub(m, simdf32_mul(m2, simdf32_set(0.5f))));
    res = simdf32_fmadd(e, LN2f_HI, res);

    // Special cases
    const simd_float VM_SMALLEST_NORMALF = simdf32_set(1.17549435e-38f);
    __mmask16 overflow =_mm512_cmp_epi32_mask(simdi32_is_finite(x_init), _mm512_setzero_si512(), _MM_CMPINT_EQ);
    __mmask16 underflow = _mm512_cmp_ps_mask(x_init, VM_SMALLEST_NORMALF, _CMP_LT_OS);

    const simd_float negNanVec = simdf32_set(-std::numeric_limits<float>::quiet_NaN());
    const simd_float negInfVec = simdf32_set(-std::numeric_limits<float>::infinity());
    // if overflow(+- INF or NaN) gives x_init
    res = _mm512_mask_blend_ps(overflow, res, x_init);
    // if underflow(<1.17549435e-38f) gives -NAN
    res = _mm512_mask_blend_ps(underflow, res, negNanVec);
    simd_int x_exponent = simdi_and(xi, simdi32_set(0x7F800000));
    // if x == 0 or subnormal gives -INF
    __mmask16 maskZeroOrSubnormal = _mm512_cmp_epi32_mask(x_exponent, _mm512_setzero_si512(), _MM_CMPINT_EQ); // x == 0 or subnormal
    res = _mm512_mask_blend_ps(maskZeroOrSubnormal, res, negInfVec );
    return res;
}
#elif defined(MMSEQS_AVX512VL_MASKS)
static inline simd_float simdf32_log(simd_float x_init) {
    // Same as AVX2 but uses masked to avoid having to convert mask to vector back and forth 
    // Constants
    const simd_float LN2f_HI = simdf32_set(0.693359375f);
    const simd_float LN2f_LO = simdf32_set(-2.12194440e-4f);
    const simd_float P0LOGF  = simdf32_set(3.3333331174E-1f);
    const simd_float P1LOGF  = simdf32_set(-2.4999993993E-1f);
    const simd_float P2LOGF  = simdf32_set(2.0000714765E-1f);
    const simd_float P3LOGF  = simdf32_set(-1.6668057665E-1f);
    const simd_float P4LOGF  = simdf32_set(1.4249322787E-1f);
    const simd_float P5LOGF  = simdf32_set(-1.2420140846E-1f);
    const simd_float P6LOGF  = simdf32_set(1.1676998740E-1f);
    const simd_float P7LOGF  = simdf32_set(-1.1514610310E-1f);
    const simd_float P8LOGF  = simdf32_set(7.0376836292E-2f);
    const simd_float SQRT2_threshold   = simdf32_set(1.41421356237309504880*0.5);
    const simd_float one = simdf32_set(1.0f);

    // separate mantissa from exponent
    simd_int xi = simdf_f2icast(x_init);
    simd_int mi = simdi_or(simdi_and(xi, simdi32_set(0x007FFFFF)), simdi32_set(0x3F000000));
    simd_float m = simdi_i2fcast(mi);

    simd_int ei = simdi32_sub(simdi32_srli(simdi32_slli(xi, 1), 24), simdi32_set(0x7F));
    simd_float e = simdi32_i2f(ei);
    __mmask8 blend_mask = _mm256_cmp_ps_mask(m, SQRT2_threshold, _CMP_GT_OS);
    __mmask8 not_blend_mask = _mm256_cmp_ps_mask(m, SQRT2_threshold, _CMP_LE_OQ);
    simd_float m_2 = simdf32_add(m, m);

    m = _mm256_mask_blend_ps(not_blend_mask, m, m_2);
    m = simdf32_sub(m, one);

    simd_float e_1 = simdf32_add(e, one);
    e = _mm256_mask_blend_ps(blend_mask, e, e_1);

    simd_float res = polynomial_8(m, P0LOGF, P1LOGF, P2LOGF, P3LOGF, P4LOGF, P5LOGF, P6LOGF, P7LOGF, P8LOGF);
    simd_float m2 = simdf32_mul(m, m);
    res = simdf32_mul(res, simdf32_mul(m2, m));

    res = simdf32_fmadd(e, LN2f_LO, res);
    res = simdf32_add(res, simdf32_sub(m, simdf32_mul(m2, simdf32_set(0.5f))));
    res = simdf32_fmadd(e, LN2f_HI, res);

    // Special cases
    const simd_float VM_SMALLEST_NORMALF = simdf32_set(1.17549435e-38f);
    __mmask8 overflow =_mm256_cmp_epi32_mask(simdi32_is_finite(x_init), _mm256_setzero_si256(), _MM_CMPINT_EQ);
    __mmask8 underflow = _mm256_cmp_ps_mask(x_init, VM_SMALLEST_NORMALF, _CMP_LT_OS);

    const simd_float negNanVec = simdf32_set(-std::numeric_limits<float>::quiet_NaN());
    const simd_float negInfVec = simdf32_set(-std::numeric_limits<float>::infinity());
    // if overflow(+- INF or NaN) gives x_init
    res = _mm256_mask_blend_ps(overflow, res, x_init);
    // if underflow(<1.17549435e-38f) gives -NAN
    res = _mm256_mask_blend_ps(underflow, res, negNanVec);
    simd_int x_exponent = simdi_and(xi, simdi32_set(0x7F800000));
    // if x == 0 or subnormal gives -INF
    __mmask8 maskZeroOrSubnormal = _mm256_cmp_epi32_mask(x_exponent, _mm256_setzero_si256(), _MM_CMPINT_EQ); // x == 0 or subnormal
    res = _mm256_mask_blend_ps(maskZeroOrSubnormal, res, negInfVec );
    return res;
}
#else
static inline simd_float simdf32_log(simd_float x_init) {
    // Constants
    const simd_float LN2f_HI = simdf32_set(0.693359375f);
    const simd_float LN2f_LO = simdf32_set(-2.12194440e-4f);
    const simd_float P0LOGF  = simdf32_set(3.3333331174E-1f);
    const simd_float P1LOGF  = simdf32_set(-2.4999993993E-1f);
    const simd_float P2LOGF  = simdf32_set(2.0000714765E-1f);
    const simd_float P3LOGF  = simdf32_set(-1.6668057665E-1f);
    const simd_float P4LOGF  = simdf32_set(1.4249322787E-1f);
    const simd_float P5LOGF  = simdf32_set(-1.2420140846E-1f);
    const simd_float P6LOGF  = simdf32_set(1.1676998740E-1f);
    const simd_float P7LOGF  = simdf32_set(-1.1514610310E-1f);
    const simd_float P8LOGF  = simdf32_set(7.0376836292E-2f);
    const simd_float SQRT2_threshold   = simdf32_set(1.41421356237309504880*0.5);
    const simd_float one = simdf32_set(1.0f);

    // separate mantissa from exponent
    simd_int xi = simdf_f2icast(x_init);
    simd_int mi = simdi_or(simdi_and(xi, simdi32_set(0x007FFFFF)), simdi32_set(0x3F000000));
    simd_float m = simdi_i2fcast(mi);

    simd_int ei = simdi32_sub(simdi32_srli(simdi32_slli(xi, 1), 24), simdi32_set(0x7F));
    simd_float e = simdi32_i2f(ei);
    simd_float blend_mask = simdf32_gt(m, SQRT2_threshold);
    simd_float not_blend_mask = simdf32_le(m, SQRT2_threshold);
    simd_float m_2 = simdf32_add(m, m);

    m = simdf32_blendv_ps(m, m_2, not_blend_mask);
    m = simdf32_sub(m, one);

    simd_float e_1 = simdf32_add(e, one);
    e = simdf32_blendv_ps(e, e_1, blend_mask);

    simd_float res = polynomial_8(m, P0LOGF, P1LOGF, P2LOGF, P3LOGF, P4LOGF, P5LOGF, P6LOGF, P7LOGF, P8LOGF);
    simd_float m2 = simdf32_mul(m, m);
    res = simdf32_mul(res, simdf32_mul(m2, m));

    res = simdf32_fmadd(e, LN2f_LO, res);
    res = simdf32_add(res, simdf32_sub(m, simdf32_mul(m2, simdf32_set(0.5f))));
    res = simdf32_fmadd(e, LN2f_HI, res);

    // Special cases
    const simd_float VM_SMALLEST_NORMALF = simdf32_set(1.17549435e-38f);
    simd_float overflow = simdi_i2fcast(simdi_xor(simdi32_is_finite(x_init), simdi32_set(-1)));
    simd_float underflow = simdf32_lt(x_init, VM_SMALLEST_NORMALF);

    const simd_float negNanVec = simdf32_set(-std::numeric_limits<float>::quiet_NaN());
    const simd_float negInfVec = simdf32_set(-std::numeric_limits<float>::infinity());
    // if overflow(+- INF or NaN) gives x_init
    res = simdf32_blendv_ps(res, x_init, overflow);
    // if underflow(<1.17549435e-38f) gives -NAN
    res = simdf32_blendv_ps(res, negNanVec, underflow);
    simd_int x_exponent = simdi_and(xi, simdi32_set(0x7F800000));
    // if x == 0 or subnormal gives -INF
    simd_float maskZeroOrSubnormal = simdi_i2fcast(simdi32_eq(x_exponent, simdi32_set(0))); // x == 0 or subnormal
    res = simdf32_blendv_ps(res, negInfVec, maskZeroOrSubnormal);
    return res;
}
#endif

inline float ScalarProd20(const float* qi, const float* tj) {
//#ifdef AVX
//  float __attribute__((aligned(ALIGN_FLOAT))) res;
//  __m256 P; // query 128bit SSE2 register holding 4 floats
//  __m256 S; // aux register
//  __m256 R; // result
//  __m256* Qi = (__m256*) qi;
//  __m256* Tj = (__m256*) tj;
//
//  R = _mm256_mul_ps(*(Qi++),*(Tj++));
//  P = _mm256_mul_ps(*(Qi++),*(Tj++));
//  S = _mm256_mul_ps(*Qi,*Tj); // floats A, B, C, D, ?, ?, ? ,?
//  R = _mm256_add_ps(R,P);     // floats 0, 1, 2, 3, 4, 5, 6, 7
//  P = _mm256_permute2f128_ps(R, R, 0x01); // swap hi and lo 128 bits: 4, 5, 6, 7, 0, 1, 2, 3
//  R = _mm256_add_ps(R,P);     // 0+4, 1+5, 2+6, 3+7, 0+4, 1+5, 2+6, 3+7
//  R = _mm256_add_ps(R,S);     // 0+4+A, 1+5+B, 2+6+C, 3+7+D, ?, ?, ? ,?
//  R = _mm256_hadd_ps(R,R);    // 04A15B, 26C37D, ?, ?, 04A15B, 26C37D, ?, ?
//  R = _mm256_hadd_ps(R,R);    // 01234567ABCD, ?, 01234567ABCD, ?, 01234567ABCD, ?, 01234567ABCD, ?
//  _mm256_store_ps(&res, R);
//  return res;
//#else
//
//
//TODO fix this
    float __attribute__((aligned(16))) res;
    __m128 P; // query 128bit SSE2 register holding 4 floats
    __m128 R;// result
    __m128* Qi = (__m128*) qi;
    __m128* Tj = (__m128*) tj;

    __m128 P1 = _mm_mul_ps(*(Qi),*(Tj));
    __m128 P2 = _mm_mul_ps(*(Qi+1),*(Tj+1));
    __m128 R1 = _mm_add_ps(P1, P2);

    __m128 P3 = _mm_mul_ps(*(Qi + 2), *(Tj + 2));
    __m128 P4 = _mm_mul_ps(*(Qi + 3), *(Tj + 3));
    __m128 R2 = _mm_add_ps(P3, P4);
    __m128 P5 = _mm_mul_ps(*(Qi+4), *(Tj+4));

    R = _mm_add_ps(R1, R2);
    R = _mm_add_ps(R,P5);

//    R = _mm_hadd_ps(R,R);
//    R = _mm_hadd_ps(R,R);
    P = _mm_shuffle_ps(R, R, _MM_SHUFFLE(2,0,2,0));
    R = _mm_shuffle_ps(R, R, _MM_SHUFFLE(3,1,3,1));
    R = _mm_add_ps(R,P);
    P = _mm_shuffle_ps(R, R, _MM_SHUFFLE(2,0,2,0));
    R = _mm_shuffle_ps(R, R, _MM_SHUFFLE(3,1,3,1));
    R = _mm_add_ps(R,P);
    _mm_store_ss(&res, R);
    return res;
//#endif
//    return tj[0] * qi[0] + tj[1] * qi[1] + tj[2] * qi[2] + tj[3] * qi[3]
//            + tj[4] * qi[4] + tj[5] * qi[5] + tj[6] * qi[6] + tj[7] * qi[7]
//            + tj[8] * qi[8] + tj[9] * qi[9] + tj[10] * qi[10] + tj[11] * qi[11]
//            + tj[12] * qi[12] + tj[13] * qi[13] + tj[14] * qi[14]
//            + tj[15] * qi[15] + tj[16] * qi[16] + tj[17] * qi[17]
//            + tj[18] * qi[18] + tj[19] * qi[19];
}


// ---------------------------------------------------------------------------
// Batched 8-bit saturating ungapped diagonal scoring (8 positions x 16 lanes).
// Each aligned 32-byte column holds signed score deltas; sentinel index 31 is 0.
// Running scores and maxima use signed bytes shifted by -128 (range [0, 255]),
// so one signed saturating add implements the clipped [0, 255] recurrence.
// Uniform 16-lane width keeps posMatches in L1D, matches core LFB concurrency,
// and avoids register spills / tail-padding bloat on AVX2 and AVX-512.
// ---------------------------------------------------------------------------
#define UNGAPPED_SIMD_LANES 16
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
typedef int8x16_t ungapped_vec_t;
#define ungapped_set1_epi8(x) vdupq_n_s8((int8_t)(x))
#define ungapped_store(p, v) vst1q_s8((int8_t *)(p), (v))
#else
typedef __m128i ungapped_vec_t;
#define ungapped_set1_epi8(x) _mm_set1_epi8(x)
#define ungapped_store(p, v) _mm_store_si128((__m128i *)(p), (v))
#endif

#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
#define UNGAPPED_HAS_PAIR32 1

static inline void simdui8_load_transpose16x8_neon(
        const unsigned char * const *ptrs, size_t pos, uint8x16_t cols[8]) {
    uint16x8_t b[8];
    for (unsigned int k = 0; k < 8u; k += 2u) {
        const uint8x16_t r0 = vcombine_u8(vld1_u8(ptrs[k]      + pos), vld1_u8(ptrs[k + 8u] + pos));
        const uint8x16_t r1 = vcombine_u8(vld1_u8(ptrs[k + 1u] + pos), vld1_u8(ptrs[k + 9u] + pos));
        b[k]      = vreinterpretq_u16_u8(vtrn1q_u8(r0, r1));
        b[k + 1u] = vreinterpretq_u16_u8(vtrn2q_u8(r0, r1));
    }
    for (unsigned int g = 0; g < 8u; g += 4u) {
        for (unsigned int j = 0; j < 2u; ++j) {
            const uint16x8_t x = b[g + j], y = b[g + j + 2u];
            b[g + j] = vtrn1q_u16(x, y); b[g + j + 2u] = vtrn2q_u16(x, y);
        }
    }
    for (unsigned int k = 0; k < 4u; ++k) {
        const uint32x4_t x = vreinterpretq_u32_u16(b[k]), y = vreinterpretq_u32_u16(b[k + 4u]);
        cols[k]      = vreinterpretq_u8_u32(vtrn1q_u32(x, y));
        cols[k + 4u] = vreinterpretq_u8_u32(vtrn2q_u32(x, y));
    }
}

static inline void simdui8_mask_cols16x8_neon(uint8x16_t cols[8], const unsigned int *lens, size_t pos) {
    const uint32x4_t vPos = vdupq_n_u32((uint32_t)pos);
    uint16x4_t r[4];
    for (unsigned int i = 0; i < 4u; ++i) {
        r[i] = vqmovn_u32(vqsubq_u32(vld1q_u32(lens + (i << 2)), vPos));
    }
    uint8x16_t vRem = vcombine_u8(vqmovn_u16(vcombine_u16(r[0], r[1])), vqmovn_u16(vcombine_u16(r[2], r[3])));
    const uint8x16_t v31 = vdupq_n_u8(31), vOne = vdupq_n_u8(1);
    for (unsigned int p = 0; p < 8u; ++p) {
        cols[p] = vbslq_u8(vceqzq_u8(vRem), v31, cols[p]);
        vRem = vqsubq_u8(vRem, vOne);
    }
}

// Interleave two independent groups and reuse each 32-byte profile load across all 32 lanes.
#if defined(__GNUC__) || defined(__clang__)
static inline __attribute__((always_inline)) void simdui8_score_block32x8_neon(
#else
static inline void simdui8_score_block32x8_neon(
#endif
        const unsigned char * const *p0, const unsigned int *l0,
        const unsigned char * const *p1, const unsigned int *l1,
        size_t pos, const unsigned char *prof32,
        int8x16_t *score0, int8x16_t *max0, int8x16_t *score1, int8x16_t *max1) {
    uint8x16_t c0[8], c1[8];
    simdui8_load_transpose16x8_neon(p0, pos, c0);
    if (l0 != NULL) {
        simdui8_mask_cols16x8_neon(c0, l0, pos);
    }
    simdui8_load_transpose16x8_neon(p1, pos, c1);
    if (l1 != NULL) {
        simdui8_mask_cols16x8_neon(c1, l1, pos);
    }
    int8x16_t s0 = *score0, m0 = *max0;
    int8x16_t s1 = *score1, m1 = *max1;
    for (unsigned int p = 0; p < 8u; ++p) {
        const uint8x16x2_t tbl = vld1q_u8_x2(prof32 + (p << 5));
        s0 = vqaddq_s8(s0, vreinterpretq_s8_u8(vqtbl2q_u8(tbl, c0[p])));
        s1 = vqaddq_s8(s1, vreinterpretq_s8_u8(vqtbl2q_u8(tbl, c1[p])));
        m0 = vmaxq_s8(m0, s0);
        m1 = vmaxq_s8(m1, s1);
    }
    *score0 = s0; *max0 = m0;
    *score1 = s1; *max1 = m1;
}

#if defined(__GNUC__) || defined(__clang__)
static inline __attribute__((always_inline)) void simdui8_score_block8(
#else
static inline void simdui8_score_block8(
#endif
        const unsigned char * const *ptrs, const unsigned int *lens, size_t pos,
        const unsigned char *prof32,
        int8x16_t *score, int8x16_t *maxVec) {
    uint8x16_t cols[8];
    simdui8_load_transpose16x8_neon(ptrs, pos, cols);
    if (lens != NULL) {
        simdui8_mask_cols16x8_neon(cols, lens, pos);
    }
    int8x16_t s = *score, m = *maxVec;
    for (unsigned int p = 0; p < 8u; ++p) {
        const uint8x16x2_t tbl = vld1q_u8_x2(prof32 + (p << 5));
        s = vqaddq_s8(s, vreinterpretq_s8_u8(vqtbl2q_u8(tbl, cols[p])));
        m = vmaxq_s8(m, s);
    }
    *score = s; *maxVec = m;
}
#else
static inline void simdui8_transpose16x8_sse(const unsigned char * const *ptrs, size_t pos, __m128i cols[8]) {
    __m128i r[8], a[8], b[8], c[8];
    for (unsigned int k = 0; k < 8u; ++k) {
        r[k] = _mm_unpacklo_epi64(_mm_loadl_epi64((const __m128i *)(ptrs[k] + pos)),
                                  _mm_loadl_epi64((const __m128i *)(ptrs[k + 8u] + pos)));
    }
    for (unsigned int k = 0; k < 4u; ++k) { a[k] = _mm_unpacklo_epi8(r[2*k], r[2*k+1]);  a[k+4] = _mm_unpackhi_epi8(r[2*k], r[2*k+1]); }
    for (unsigned int k = 0; k < 4u; ++k) { b[k] = _mm_unpacklo_epi16(a[2*k], a[2*k+1]); b[k+4] = _mm_unpackhi_epi16(a[2*k], a[2*k+1]); }
    for (unsigned int k = 0; k < 4u; ++k) { c[k] = _mm_unpacklo_epi32(b[2*k], b[2*k+1]); c[k+4] = _mm_unpackhi_epi32(b[2*k], b[2*k+1]); }
    for (unsigned int k = 0; k < 4u; ++k) {
        unsigned int out = ((k & 1u) << 2) | (k & 2u);
        cols[out] = _mm_unpacklo_epi64(c[2*k], c[2*k+1]); cols[out + 1] = _mm_unpackhi_epi64(c[2*k], c[2*k+1]);
    }
}

static inline void simdui8_mask_cols16x8_sse(__m128i cols[8], const unsigned int *lens, size_t pos) {
    const __m128i vPos = _mm_set1_epi32((int)pos);
    __m128i d[4];
    for (unsigned int i = 0; i < 4u; ++i) {
        d[i] = _mm_sub_epi32(_mm_loadu_si128((const __m128i *)(lens + (i << 2))), vPos);
    }
    __m128i vRem = _mm_packus_epi16(_mm_packs_epi32(d[0], d[1]), _mm_packs_epi32(d[2], d[3]));
    const __m128i vZero = _mm_setzero_si128(), vOne = _mm_set1_epi8(1), v31 = _mm_set1_epi8(31);
    for (unsigned int p = 0; p < 8u; ++p) {
        cols[p] = _mm_blendv_epi8(cols[p], v31, _mm_cmpeq_epi8(vRem, vZero));
        vRem = _mm_subs_epu8(vRem, vOne);
    }
}

#if defined(__GNUC__) || defined(__clang__)
static inline __attribute__((always_inline)) void simdui8_score_block8(
#else
static inline void simdui8_score_block8(
#endif
        const unsigned char * const *ptrs, const unsigned int *lens, size_t pos,
        const unsigned char *prof32,
        ungapped_vec_t *score, ungapped_vec_t *maxVec) {
    __m128i cols[8];
    simdui8_transpose16x8_sse(ptrs, pos, cols);
    if (lens != NULL) {
        simdui8_mask_cols16x8_sse(cols, lens, pos);
    }
#if defined(AVX512)
    const __m128i v15 = _mm_set1_epi8(15);
#else
    const __m128i vNeg16 = _mm_set1_epi8(-16), v80 = _mm_set1_epi8((char)0x80);
#endif
    __m128i s = *score, m = *maxVec;
    for (unsigned int p = 0; p < 8u; ++p) {
        const __m128i *pCol = (const __m128i *)(prof32 + (p << 5));
        const __m128i p0 = _mm_load_si128(pCol), p1 = _mm_load_si128(pCol + 1);
        const __m128i idx = cols[p];
#if defined(AVX512)
        const __m128i sub = _mm_mask_shuffle_epi8(_mm_shuffle_epi8(p0, idx), _mm_cmpgt_epi8_mask(idx, v15), p1, idx);
#else
        // Two-table 32-entry PSHUFB lookup: bit 7 of (idx - 16) zeroes the non-matching 16-entry half.
        const __m128i idx1 = _mm_adds_epi8(idx, vNeg16);
        const __m128i sub  = _mm_or_si128(_mm_shuffle_epi8(p0, _mm_xor_si128(idx1, v80)), _mm_shuffle_epi8(p1, idx1));
#endif
        s = _mm_adds_epi8(s, sub);
        m = _mm_max_epi8(m, s);
    }
    *score = s; *maxVec = m;
}
#endif


#endif //SIMD_H
