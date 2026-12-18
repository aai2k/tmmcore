/*
 * Included by rta_lanes.h for each lane width. After the first absorbing or
 * evanescent film all four entries of the product may be complex, even when
 * the next film is transparent. Keep the order of the scalar cx operations.
 */
#include "rta_complex_phase.h"

typedef struct { FN(_cx) a, b, c, d; } FN(_mat2);

static TARGET inline int FN(_bounded)(FN(_cx) z) {
    V limit = SPLAT(MATRIX_RESCALE_THRESHOLD);
    return ALL_LE(ABS(z.re), limit) && ALL_LE(ABS(z.im), limit);
}

/* Macleod, 5th ed., p. 42, Eqs. 2.111 and 2.113. The two off-diagonals
 * carry -i for the time factor exp(-iwt). */
static TARGET inline int FN(_matmul)(FN(_mat2) *m, FN(_cx) cosine, FN(_cx) sine, FN(_cx) eta) {
    FN(_cx) neg_i = { SPLAT(0.0), SPLAT(-1.0) };
    FN(_cx) b = FN(_cmul)(neg_i, FN(_cdiv)(sine, eta));
    FN(_cx) c = FN(_cmul)(neg_i, FN(_cmul)(eta, sine));
    FN(_mat2) r;
    r.a = FN(_cadd)(FN(_cmul)(m->a, cosine), FN(_cmul)(m->b, c));
    r.b = FN(_cadd)(FN(_cmul)(m->a, b), FN(_cmul)(m->b, cosine));
    r.c = FN(_cadd)(FN(_cmul)(m->c, cosine), FN(_cmul)(m->d, c));
    r.d = FN(_cadd)(FN(_cmul)(m->c, b), FN(_cmul)(m->d, cosine));
    *m = r;
    return FN(_bounded)(r.a) && FN(_bounded)(r.b) && FN(_bounded)(r.c) && FN(_bounded)(r.d);
}

static TARGET inline int FN(_complex_film)(const FN(_rays) *rays, const double *nk, double d,
                                           FN(_mat2) *m) {
    FN(_complex_phase) phase;
    if (!FN(_complex_propagation)(rays, nk, d, &phase)) return 0;
    FN(_mat2) next[2];
    for (int p = 0; p < rays->count; ++p) {
        FN(_cx) eta = rays->pol + p == 0 ? FN(_cmul)(phase.n, phase.angle) : FN(_cdiv)(phase.n, phase.angle);
        next[p] = m[p];
        if (!FN(_matmul)(&next[p], phase.cosine, phase.sine, eta)) return 0;
    }
    /* A rescale in either polarization requires the scalar log scale. */
    for (int p = 0; p < rays->count; ++p) m[p] = next[p];
    return 1;
}

static TARGET inline void FN(_unpack_complex)(mat2 *out, const FN(_mat2) *m) {
    double ar[LANES], ai[LANES], br[LANES], bi[LANES], cr[LANES], ci[LANES], dr[LANES], di[LANES];
    STORE(ar, m->a.re); STORE(ai, m->a.im);
    STORE(br, m->b.re); STORE(bi, m->b.im);
    STORE(cr, m->c.re); STORE(ci, m->c.im);
    STORE(dr, m->d.re); STORE(di, m->d.im);
    for (int j = 0; j < LANES; ++j) {
        out[j].a = cmk(ar[j], ai[j]); out[j].b = cmk(br[j], bi[j]);
        out[j].c = cmk(cr[j], ci[j]); out[j].d = cmk(dr[j], di[j]);
    }
}

NOINLINE static TARGET int FN(_complex_prefix)(const FN(_rays) *rays, rta_group *group,
                                              const FN(_matrix) *prefix, int first) {
    const grid_layout *g = rays->grid;
    FN(_mat2) m[2];
    V zero = SPLAT(0.0);
    for (int p = 0; p < rays->count; ++p) {
        FN(_mat2) init = { { prefix[p].a, zero }, { zero, prefix[p].b },
                           { zero, prefix[p].c }, { prefix[p].d, zero } };
        m[p] = init;
    }
    int i = first;
    for (; i < g->N; ++i) {
        double d = g->thick[i];
        if (!(d > 0.0)) continue;
        const double *nk = g->matNK + 2 * ((size_t)i * g->nLam + rays->li);
        if (!FN(_complex_film)(rays, nk, d, m)) break;
    }
    if (i > 0) {
        for (int p = 0; p < rays->count; ++p) FN(_unpack_complex)(group->product[p], &m[p]);
    }
    return i;
}
