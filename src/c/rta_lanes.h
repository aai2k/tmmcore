/*
 * Included once per width by rta_simd.h. Each lane is one wavelength.
 * No global -mavx2 or /arch:AVX2 is required for the native library.
 */
#if defined(__wasm_simd128__)
#define LANES 2
#define FN(name) rta_two##name
#define TARGET
#define V v128_t
#define LOAD wasm_v128_load
#define STORE wasm_v128_store
#define SPLAT wasm_f64x2_splat
#define ADD wasm_f64x2_add
#define SUB wasm_f64x2_sub
#define MUL wasm_f64x2_mul
#define DIV wasm_f64x2_div
#define SQRT wasm_f64x2_sqrt
#define ABS wasm_f64x2_abs
#define ALL_LE(a, b) wasm_i64x2_all_true(wasm_f64x2_le(a, b))
#elif defined(TMM_QUAD)
#define LANES 4
#define FN(name) rta_four##name
#if defined(_MSC_VER) && !defined(__clang__)
#define TARGET
#else
#define TARGET __attribute__((target("avx2")))
#endif
#define V __m256d
#define OP(name) _mm256_##name##_pd
#define ALL_LE(a, b) (_mm256_movemask_pd(_mm256_cmp_pd(a, b, _CMP_LE_OQ)) == 15)
#else
#define LANES 2
#define FN(name) rta_two##name
#define TARGET
#define V __m128d
#define OP(name) _mm_##name##_pd
#define ALL_LE(a, b) (_mm_movemask_pd(_mm_cmple_pd(a, b)) == 3)
#endif

#ifndef __wasm_simd128__
#define LOAD OP(loadu)
#define STORE OP(storeu)
#define SPLAT OP(set1)
#define ADD OP(add)
#define SUB OP(sub)
#define MUL OP(mul)
#define DIV OP(div)
#define SQRT OP(sqrt)
#define ABS(x) OP(andnot)(SPLAT(-0.0), (x))
#endif

/* For transparent, propagating films the diagonal is real and the other
 * entries are imaginary. Store just those four components. Macleod, 5th ed.,
 * p. 42, Eqs. 2.111 and 2.113, with the time convention of tmm_internal.h. */
typedef struct { V a, b, c, d; } FN(_matrix);

static TARGET inline int FN(_multiply)(FN(_matrix) *m, V cosine, V sine, V eta) {
    /* Match cdiv(sinD, eta) in phaseMatrix, including its rounding. */
    V y = MUL(sine, eta);
    V b = SUB(SPLAT(0.0), DIV(y, MUL(eta, eta)));
    V c = SUB(SPLAT(0.0), y);
    FN(_matrix) r;
    r.a = SUB(MUL(m->a, cosine), MUL(m->b, c));
    r.b = ADD(MUL(m->a, b), MUL(m->b, cosine));
    r.c = ADD(MUL(m->c, cosine), MUL(m->d, c));
    r.d = SUB(MUL(m->d, cosine), MUL(m->c, b));
    *m = r;
    V limit = SPLAT(MATRIX_RESCALE_THRESHOLD);
    return ALL_LE(ABS(r.a), limit) && ALL_LE(ABS(r.b), limit) &&
           ALL_LE(ABS(r.c), limit) && ALL_LE(ABS(r.d), limit);
}

static TARGET inline void FN(_unpack)(mat2 *out, FN(_matrix) m) {
    double a[LANES], b[LANES], c[LANES], d[LANES];
    STORE(a, m.a); STORE(b, m.b); STORE(c, m.c); STORE(d, m.d);
    for (int j = 0; j < LANES; ++j) {
        out[j].a = cmk(a[j], 0.0); out[j].b = cmk(0.0, b[j]);
        out[j].c = cmk(0.0, c[j]); out[j].d = cmk(d[j], 0.0);
    }
}

/* Snell's law and phase thickness (Macleod pp. 337-339, Eqs. 9.2, 9.5).
 * Keep the operations of snellCosTheta and csqrt_ for positive real cos².
 * Other films continue with the full complex product. */
typedef struct {
    V k0, transverse, nr2, room;
    const grid_layout *grid;
    int li, normal, pol, count;
} FN(_rays);
typedef struct { V angle, cosine, sine; } FN(_phase);

static TARGET inline FN(_rays) FN(_setup)(const rta_band *band, int li, const rta_group *group) {
    const grid_layout *g = band->grid;
    double transverse[LANES], nr2[LANES], room[LANES];
    int normal = 1;
    for (int j = 0; j < LANES; ++j) {
        double n = g->n0arr[2 * (li + j)];
        incidence_t a = group->angles[j];
        double nc = n * a.cos0.re;
        transverse[j] = n * a.sin0.re;
        nr2[j] = n * n;
        room[j] = nr2[j] - 2.0 * (nc * nc);
        normal &= !group->oblique[j] && isfinite(n);
    }
    FN(_rays) rays;
    rays.k0 = DIV(SPLAT(2.0 * PI), LOAD(g->lambdas + li));
    rays.transverse = LOAD(transverse);
    rays.nr2 = LOAD(nr2);
    rays.room = LOAD(room);
    rays.grid = g;
    rays.li = li;
    rays.normal = normal;
    rays.pol = band->pol;
    rays.count = normal ? 1 : band->nPol;
    return rays;
}

static TARGET inline void FN(_sincos)(V delta, V *cosine, V *sine) {
    double phase[LANES], cs[LANES], sn[LANES];
    STORE(phase, delta);
    for (int j = 0; j < LANES; ++j) {
        cs[j] = cos(phase[j]);
        sn[j] = sin(phase[j]);
    }
    *cosine = LOAD(cs);
    *sine = LOAD(sn);
}

static TARGET inline int FN(_propagation)(const FN(_rays) *rays, V n, double d, FN(_phase) *out) {
    V n2 = MUL(n, n);
    V one = SPLAT(1.0);
    if (!ALL_LE(SPLAT(DBL_MIN), n2) || !ALL_LE(n2, SPLAT(DBL_MAX))) return 0;
    out->angle = one;
    if (!rays->normal) {
        if (!ALL_LE(rays->room, ABS(SUB(n2, rays->nr2)))) return 0;
        V s = DIV(MUL(rays->transverse, n), n2);
        V q = SUB(one, MUL(s, s));
        if (!ALL_LE(SPLAT(DBL_MIN), q)) return 0;
        out->angle = SQRT(SQRT(MUL(q, q)));
    }
    V delta = MUL(MUL(n, MUL(rays->k0, SPLAT(d))), out->angle);
    if (!ALL_LE(ABS(delta), SPLAT(DBL_MAX))) return 0;
    FN(_sincos)(delta, &out->cosine, &out->sine);
    return 1;
}

static TARGET inline int FN(_film)(const FN(_rays) *rays, const double *nk, double d, FN(_matrix) *m) {
    double indices[LANES];
    for (int j = 0; j < LANES; ++j) {
        if (nk[2 * j + 1] != 0.0) return 0;
        indices[j] = nk[2 * j];
    }
    V n = LOAD(indices);
    FN(_phase) phase;
    if (!FN(_propagation)(rays, n, d, &phase)) return 0;
    /* Tilted admittances (Macleod p. 339, Eqs. 9.6-9.7). Commit the layer
     * only once both products are known to need no rescaling. */
    V eta = MUL(n, phase.angle);
    FN(_matrix) next[2];
    for (int p = 0; p < rays->count; ++p) {
        V admittance = rays->pol + p == 0 ? eta : DIV(eta, MUL(phase.angle, phase.angle));
        next[p] = m[p];
        if (!FN(_multiply)(&next[p], phase.cosine, phase.sine, admittance)) return 0;
    }
    for (int p = 0; p < rays->count; ++p) m[p] = next[p];
    return 1;
}

#if defined(_MSC_VER)
#define NOINLINE __declspec(noinline)
#else
#define NOINLINE __attribute__((noinline))
#endif

#include "rta_complex.h"

NOINLINE static TARGET int FN(_prefix)(const rta_band *band, int li, rta_group *group) {
    const grid_layout *g = band->grid;
    FN(_rays) rays = FN(_setup)(band, li, group);
    FN(_matrix) identity = { SPLAT(1.0), SPLAT(0.0), SPLAT(0.0), SPLAT(1.0) };
    FN(_matrix) m[2] = { identity, identity };
    int i = 0;
    for (; i < g->N; ++i) {
        double d = g->thick[i];
        if (!(d > 0.0)) continue;
        const double *nk = g->matNK + 2 * ((size_t)i * g->nLam + li);
        if (!FN(_film)(&rays, nk, d, m)) return FN(_complex_prefix)(&rays, group, m, i);
    }
    if (i > 0) {
        for (int p = 0; p < rays.count; ++p) FN(_unpack)(group->product[p], m[p]);
    }
    return i;
}

#undef LANES
#undef FN
#undef TARGET
#undef NOINLINE
#undef V
#undef OP
#undef LOAD
#undef STORE
#undef SPLAT
#undef ADD
#undef SUB
#undef MUL
#undef DIV
#undef SQRT
#undef ABS
#undef ALL_LE
