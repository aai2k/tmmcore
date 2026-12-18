/*
 * Native builds select a width once per spectrum. Keep the four-wide code
 * out of the baseline functions, including when compiling with LTO.
 */
#ifndef TMM_RTA_SIMD_H
#define TMM_RTA_SIMD_H

#include "tmm_internal.h"
#include <float.h>

typedef struct {
    const grid_layout *grid;
    const double *incoherent;
    int pol, nPol;
    double **out;
    double *layers;
} rta_band;

typedef struct {
    incidence_t angles[4];
    int oblique[4];
    mat2 product[2][4];
    int first;
} rta_group;

#if !defined(TMM_NO_SIMD) && defined(__wasm_simd128__)
#include <wasm_simd128.h>
#define TMM_PAIR
#include "rta_lanes.h"

#elif !defined(TMM_NO_SIMD) && !defined(_M_ARM64EC) && \
      (defined(__x86_64__) || defined(_M_X64)) && \
      (defined(__GNUC__) || defined(__clang__) || defined(_MSC_VER))
#include <immintrin.h>
#define TMM_PAIR
#include "rta_lanes.h"

#ifndef TMM_NO_AVX2
#define TMM_QUAD
#include "rta_lanes.h"

#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
static int rta_has_avx2(void) {
    int cpu[4];
    __cpuid(cpu, 0);
    if (cpu[0] < 7) return 0;
    __cpuidex(cpu, 1, 0);
    /* Both the CPU and the operating system must support XMM and YMM state. */
    if ((cpu[2] & 0x18000000) != 0x18000000 || (_xgetbv(0) & 6) != 6) return 0;
    __cpuidex(cpu, 7, 0);
    return (cpu[1] & (1 << 5)) != 0;
}
#else
static int rta_has_avx2(void) { return __builtin_cpu_supports("avx2") != 0; }
#endif
#endif
#endif

static int rta_width(const grid_layout *g, const double *incoherent) {
    if (incoherent || g->N == 0 || g->nLam < 2) return 1;
#ifdef TMM_QUAD
    if (g->nLam >= 4 && rta_has_avx2()) return 4;
#endif
#ifdef TMM_PAIR
    return 2;
#else
    return 1;
#endif
}

/* Number of layers completed for every wavelength in the group. */
static int rta_prefix(const rta_band *band, int li, int width, rta_group *group) {
#ifdef TMM_QUAD
    if (width == 4) return rta_four_prefix(band, li, group);
#endif
#ifdef TMM_PAIR
    if (width == 2) return rta_two_prefix(band, li, group);
#else
    (void)band; (void)li; (void)width; (void)group;
#endif
    return 0;
}

#undef TMM_QUAD
#undef TMM_PAIR
#endif
