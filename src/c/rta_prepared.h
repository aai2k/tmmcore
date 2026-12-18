/* Private to rta.c. A snapshot owns one block of samples. Each evaluation
 * supplies its own thicknesses, output buffers and working storage. */
#ifndef TMM_RTA_PREPARED_H
#define TMM_RTA_PREPARED_H

#include <limits.h>
#include <string.h>

typedef struct tmm_prepared_rta_spectrum {
    grid_layout grid;
    const double *mask;
    double *storage;
} prepared_spectrum;

/* The kernel uses signed offsets for index pairs and layer triples. */
static int prepared_grid_valid(const grid_layout *g) {
    if (g->nLam < 0 || g->nLam > INT_MAX / 2) return 0;
    if (g->N < 0 || g->N > INT_MAX / 3) return 0;
    if (g->nTheta != 1 && g->nTheta != g->nLam) return 0;
    if (!g->nLam) return 1;
    const int has_media = g->n0arr && g->nsarr && (!g->N || g->matNK);
    return g->lambdas && g->theta_deg && has_media;
}

static size_t prepared_bytes(const grid_layout *g, const double *mask) {
    if (!g->nLam) return sizeof(double);
    /* For each wavelength store lambda and an index pair per medium. */
    size_t stride = 5 + 2 * (size_t)g->N;
    size_t extra = (size_t)g->nTheta + (mask ? (size_t)g->N : 0);
    size_t limit = (size_t)-1 / sizeof(double);
    if (extra > limit || (size_t)g->nLam > (limit - extra) / stride) return 0;
    return (extra + stride * g->nLam) * sizeof(double);
}

static const double *prepared_copy(double **cursor, const double *src, size_t count) {
    double *start = *cursor;
    if (count) memcpy(start, src, count * sizeof(double));
    *cursor += count;
    return start;
}

static prepared_spectrum *prepared_snapshot(grid_layout g, const double *mask) {
    if (!prepared_grid_valid(&g)) return NULL;
    size_t bytes = prepared_bytes(&g, mask);
    if (!bytes || !valid_rta_inputs(0, mask, g.N)) return NULL;
    prepared_spectrum *h = (prepared_spectrum *)malloc(sizeof *h);
    if (!h) return NULL;
    double *cursor = (double *)malloc(bytes);
    if (!cursor) {
        free(h);
        return NULL;
    }
    h->storage = cursor;
    size_t n = (size_t)g.nLam;
    g.lambdas = prepared_copy(&cursor, g.lambdas, n);
    g.theta_deg = prepared_copy(&cursor, g.theta_deg, n ? (size_t)g.nTheta : 0);
    g.n0arr = prepared_copy(&cursor, g.n0arr, 2 * n);
    g.nsarr = prepared_copy(&cursor, g.nsarr, 2 * n);
    g.matNK = prepared_copy(&cursor, g.matNK, 2 * n * g.N);
    h->grid = g;
    h->mask = mask && n ? prepared_copy(&cursor, mask, (size_t)g.N) : NULL;
    return h;
}

/* A marked layer may disappear and return between calls. With no active
 * slab, use exactly the same coherent spectrum path as the ordinary call. */
static const double *prepared_mask(const prepared_spectrum *h, const double *thick) {
    if (!h->mask) return NULL;
    for (int i = 0; i < h->grid.N; ++i) {
        if (h->mask[i] && thick[i] > 0.0) return h->mask;
    }
    return NULL;
}

static int prepared_evaluate(const prepared_spectrum *h, const double *thick, int N,
                             int threads, double **out) {
    if (!h || N != h->grid.N || threads < 1) return 0;
    if (N && !thick) return 0;
    grid_layout g = h->grid;
    if (!g.nLam) return 1;
    for (int i = 0; i < 6; ++i) if (!out[i]) return 0;
    g.thick = thick;
    const rta_band band = { &g, prepared_mask(h, thick), 0, 2, out, NULL };
    return rta_grid(band, threads);
}

#endif
