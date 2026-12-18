/*
 * rta.c : reflectance, transmittance and absorptance of a stack, at one
 * wavelength and over a wavelength grid. Conventions are in tmm_internal.h.
 */

#include "tmm_internal.h"
#include "rta_simd.h"
#include <float.h>

/* Both directions through every coherent block use the same real transverse
 * invariant Re(n0) sin(theta0), including incidence from an absorbing slab. */
typedef struct {
    double lambda_nm;
    incidence_t a;
    int pol;
    cx n0, ns;
    const double *layers;
    int N;
    const double *incoherent;
} rta_ray;

typedef struct { int index; vec2 field; int transparent; } block_end;
/* E = 1 - R, retained separately when R rounds to one. */
typedef struct { double R, T, E; cx r; int by_transmission; } block_power;
/* Below this threshold subtracting from one loses at least seven digits. */
#define ESCAPE_THRESHOLD 1e-7

/* Walk the layers strictly between two media, in either direction. The
 * incident and exit half-spaces have indices -1 and N. */
static block_power coherent_block(const rta_ray *ray, block_end from, block_end to,
                                  const mat2 *prefix) {
    const double *layers = ray->layers;
    int step = from.index < to.index ? 1 : -1;
    cx eta0 = from.field.y;
    vec2 substrate = to.field;
    mat2 M = { {1, 0}, {0, 0}, {0, 0}, {1, 0} };
    if (prefix) M = *prefix;
    double logScale = 0.0;
    int by_transmission = from.transparent;

    for (int i = from.index + step; i != to.index; i += step) {
        cx n = cmk(layers[3 * i + 0], layers[3 * i + 1]);
        double d = layers[3 * i + 2];
        if (!(d > 0.0)) continue;
        by_transmission &= n.im == 0.0;
        cx cosThetaJ = snellCosTheta(ray->n0, ray->a, n);
        mat2 Mj = layerMatrix(n, d, ray->lambda_nm, cosThetaJ, ray->pol);
        M = matmul(M, Mj);
        logScale += layerLogScale(n, d, ray->lambda_nm, cosThetaJ) + rescaleMatrix(&M);
    }

    vec2 BC = cmatvec(M, substrate);
    cx B = BC.x, C = BC.y;
    cx eta0B = cmul(eta0, B);
    cx r = cdiv(csub(eta0B, C), cadd(eta0B, C));
    cx t = cmul(cdiv(cmul(cmk(2.0, 0.0), eta0), cadd(eta0B, C)), substrate.x);

    double T = transmittedFlux(substrate) / eta0.re * cabs2(t) * exp(-2.0 * logScale);
    if (T < 0.0) T = 0.0;
    /* Power into the exit medium is transmitted, even if it absorbs.
     * From a transparent medium, lossless films therefore give E = T. */
    double R = cabs2(r);
    double E = by_transmission ? T : 1.0 - R;
    block_power result = { R, T, E, r, by_transmission };
    return result;
}

/* Macleod 5th ed., p. 44, Eq. 2.120. Carry the normal flux unchanged
 * through clear films instead of subtracting nearly equal field products
 * at the front of a mirror. A common field scale cancels in the ratio. */
static double entrance_flux(const rta_ray *ray, block_end from, block_end to, double fallback) {
    vec2 field = to.field;
    double flux = transmittedFlux(field);
    int step = to.index < from.index ? 1 : -1;
    for (int i = to.index + step; i != from.index; i += step) {
        double d = ray->layers[3 * i + 2];
        if (!(d > 0.0)) continue;
        cx n = cmk(ray->layers[3 * i], ray->layers[3 * i + 1]);
        cx cosine = snellCosTheta(ray->n0, ray->a, n);
        field = cmatvec(layerMatrix(n, d, ray->lambda_nm, cosine, ray->pol), field);
        double scale = fmax(fmax(fabs(field.x.re), fabs(field.x.im)),
                            fmax(fabs(field.y.re), fabs(field.y.im)));
        if (!(scale > 0.0 && isfinite(scale))) return fallback;
        field.x = cmk(field.x.re / scale, field.x.im / scale);
        field.y = cmk(field.y.re / scale, field.y.im / scale);
        /* A thick evanescent film may also have a scale removed by layerMatrix. */
        flux = n.im == 0.0
            ? flux * exp(-2.0 * layerLogScale(n, d, ray->lambda_nm, cosine)) / (scale * scale)
            : transmittedFlux(field);
    }
    cx eta0 = from.field.y;
    /* With absorbing incidence, 1 - R depends on both parts of B conj(C).
     * Expand |eta B + C|² - |eta B - C|² before taking their ratio. */
    double imag = field.x.im * field.y.re - field.x.re * field.y.im;
    double E = 4.0 * (eta0.re * flux - eta0.im * imag) / cabs2(cadd(cmul(eta0, field.x), field.y));
    return isfinite(E) ? E : fallback;
}

static block_power mixed_block(const rta_ray *ray, block_end from, block_end to) {
    block_power power = coherent_block(ray, from, to, NULL);
    if (!power.by_transmission && fabs(power.E) < ESCAPE_THRESHOLD) {
        power.E = entrance_flux(ray, from, to, power.E);
    }
    return power;
}

/* Irradiance addition, Macleod 5th ed. §2.14, pp. 60-63, Eqs. 2.165,
 * 2.168-2.169, with the two directional transmittances of Byrnes,
 * arXiv:1603.02720, p. 12, Eqs. 25-30. Rear powers include propagation
 * through the joining slab. Summing from the back avoids dividing by T. */
static block_power prepend_block(const rta_ray *ray, block_end left, block_end right,
                                 block_power rear) {
    block_power front = mixed_block(ray, left, right);
    if (right.index == ray->N || front.T == 0.0) return front;
    if (rear.R == 0.0) {
        front.T *= rear.T;
        return front;
    }

    block_power reverse = mixed_block(ray, right, left);
    double denom = 1.0 - reverse.R * rear.R;
    /* Macleod Eq. 2.166, p. 61: use the escaping powers of the two
     * reflectors instead of subtracting their near-unit product from one. */
    if (right.transparent || fabs(denom) < ESCAPE_THRESHOLD) denom = reverse.E + reverse.R * rear.E;
    if (denom <= 0.0) {
        front.T = 0.0;
        return front;
    }
    double gain = front.T / denom;
    double returned = gain * rear.R * reverse.T;
    front.R += returned;
    if (!front.by_transmission) front.E -= returned;
    else if (right.transparent) front.E = gain * rear.E;
    else front.E *= 1.0 - rear.R * reverse.T / denom;
    front.T = gain * rear.T;
    return front;
}

/* At the critical angle compare the indices before rounding the cosine
 * (Macleod Eq. 9.5). At matched grazing incidence the direct cosine still
 * carries the angle when its sine has rounded to one. */
static cx slab_cosine(const rta_ray *ray, cx n) {
    double a = fabs(ray->n0.re * ray->a.sin0.re);
    if (n.im == 0.0 && n.re != ray->n0.re) {
        if (n.re < a) return cmk(0.0, sqrt((a - n.re) * (a + n.re)) / n.re);
        /* The sine can round down by one ulp, as it does at 30 degrees. */
        if (n.re - a <= DBL_EPSILON * n.re) return cmk(0.0, 0.0);
    }
    return snellCosTheta(ray->n0, ray->a, n);
}

/* A lossless slab at or above its critical angle has no propagating
 * channel. For an absorbing slab use Im(n cos theta) (Byrnes Eq. 26). */
static double slab_log_pass(cx n, cx cosine, double d_nm, double lambda_nm) {
    if (n.im == 0.0) return cosine.im == 0.0 && cosine.re != 0.0 ? 0.0 : -INFINITY;
    return -4.0 * PI * cmul(n, cosine).im * d_nm / lambda_nm;
}

static block_power mixed_power(const rta_ray *ray, block_end incident, block_end right) {
    const double *layers = ray->layers;
    block_power rear = { 0 };
    for (int i = ray->N - 1; i >= 0; i--) {
        double d = layers[3 * i + 2];
        if (!ray->incoherent[i] || !(d > 0.0)) continue;
        cx n = cmk(layers[3 * i], layers[3 * i + 1]);
        cx cosine = slab_cosine(ray, n);
        double log_pass = slab_log_pass(n, cosine, d, ray->lambda_nm);
        double pass = exp(log_pass);
        block_end left = { i, substrateVector(n, cosine, ray->pol), n.im == 0.0 };
        if (pass == 0.0) {
            rear.R = rear.T = 0.0;
            rear.E = 1.0;
        } else {
            rear = prepend_block(ray, left, right, rear);
            double round_trip = pass * pass;
            /* Even when pass rounds to one, its loss can exceed a mirror's E. */
            rear.E = -expm1(2.0 * log_pass) + round_trip * rear.E;
            rear.R *= round_trip;
            rear.T *= pass;
        }
        right = left;
    }
    return prepend_block(ray, incident, right, rear);
}

static void tmm_core(const rta_ray *ray, const mat2 *prefix,
                     double *outR, double *outT, double *outA) {
    cx eta0 = layerAdmittance(ray->n0, incidentCosTheta(ray->n0, ray->a), ray->pol);
    cx cosine = snellCosTheta(ray->n0, ray->a, ray->ns);
    block_end incident = { -1, { cmk(1.0, 0.0), eta0 }, ray->n0.im == 0.0 };
    block_end substrate = { ray->N, substrateVector(ray->ns, cosine, ray->pol), ray->ns.im == 0.0 };
    block_power power = ray->incoherent
        ? mixed_power(ray, incident, substrate)
        : coherent_block(ray, incident, substrate, prefix);
    /* Only the reflection of the first block interferes with the incident
     * wave in an absorbing ambient (Macleod §2.13, Eq. 2.163). */
    double A = layerAbsorptance(power.R, power.T, eta0, power.r);
    if (A < 0.0) A = 0.0;

    *outR = power.R; *outT = power.T; *outA = A;
}

static int valid_rta_inputs(int pol, const double *incoherent, int N) {
    if (N < 0 || (pol != 0 && pol != 1)) return 0;
    if (!incoherent) return 1;
    for (int i = 0; i < N; i++) {
        if (incoherent[i] != 0.0 && incoherent[i] != 1.0) return 0;
    }
    return 1;
}

/* ── Exported: R, T, A at one wavelength ─────────────────────────────────────
 * `layers` is N triples [n_re, n_im, d_nm], incident side first.
 * out[0..2] = R, T, A. */

TMM_EXPORT("tmm_rta_mixed")
void tmm_rta_mixed(double lambda_nm, double theta_deg, int pol,
                   double n0_re, double n0_im, double ns_re, double ns_im,
                   const double *layers, int N, const double *incoherent, double *out) {
    if (!valid_rta_inputs(pol, incoherent, N)) {
        fill_nan(out, 3);
        return;
    }
    rta_ray ray = { lambda_nm, incidence(theta_deg), pol, cmk(n0_re, n0_im),
                    cmk(ns_re, ns_im), layers, N, incoherent };
    tmm_core(&ray, NULL, &out[0], &out[1], &out[2]);
}

TMM_EXPORT("tmm_rta")
void tmm_rta(double lambda_nm, double theta_deg, int pol,
             double n0_re, double n0_im, double ns_re, double ns_im,
             const double *layers, int N, double *out) {
    tmm_rta_mixed(lambda_nm, theta_deg, pol != 0, n0_re, n0_im, ns_re, ns_im, layers, N, NULL, out);
}

/* ── R, T, A over a wavelength grid, one or both polarizations ──────────────
 *
 * Memory layout (all f64, caller-owned):
 *   lambdas   : nLam                    wavelengths (nm)
 *   theta_deg : nTheta, 1 or nLam       angle of incidence (degrees)
 *   n0arr     : nLam × 2  [re, im]      incident-medium ñ per λ
 *   nsarr     : nLam × 2  [re, im]      substrate ñ per λ
 *   matNK     : N × nLam × 2            per-layer ñ per λ, layout [layer][λ][re,im]
 *   thick     : N                       layer thicknesses (nm)
 * Outputs (each nLam): R, T, A for the requested polarization, or two
 * such triples in s, p order when both are requested. */

/* Finish each wavelength from its SIMD product. A mixed stack, scalar tail
 * or group needing the general calculation from layer zero has no prefix. */
static void grid_point(const rta_band *band, const rta_group *group, int li, int j) {
    const grid_layout *g = band->grid;
    double **out = band->out;
    int first = group->first;
    cx n0 = cmk(g->n0arr[2 * li], g->n0arr[2 * li + 1]);
    cx ns = cmk(g->nsarr[2 * li], g->nsarr[2 * li + 1]);
    if (first < g->N) layers_at(g, li, band->layers);
    rta_ray ray = { g->lambdas[li], group->angles[j], band->pol, n0, ns,
                    first ? band->layers + (size_t)3 * first : band->layers, g->N - first, band->incoherent };
    const mat2 *product = first ? &group->product[0][j] : NULL;
    tmm_core(&ray, product, &out[0][li], &out[1][li], &out[2][li]);
    if (band->nPol == 1) return;
    if (group->oblique[j]) {
        ray.pol = 1;
        const mat2 *p = first ? &group->product[1][j] : NULL;
        tmm_core(&ray, p, &out[3][li], &out[4][li], &out[5][li]);
    } else {
        /* At normal incidence the two tilted admittances coincide
         * (Macleod, 5th ed., p. 339, Eqs. 9.5-9.7). */
        for (int o = 0; o < 3; ++o) out[o + 3][li] = out[o][li];
    }
}

static void grid_group(const rta_band *band, int start, int width) {
    const grid_layout *g = band->grid;
    rta_group group;
    for (int j = 0; j < width; ++j) {
        double theta = theta_at(g->theta_deg, g->nTheta, start + j);
        group.angles[j] = incidence(theta);
        group.oblique[j] = theta != 0.0;
    }
    group.first = rta_prefix(band, start, width, &group);
    for (int j = 0; j < width; ++j) grid_point(band, &group, start + j, j);
}

#include "rta_threads.h"

static int rta_grid(rta_band band, int threads) {
    const grid_layout *g = band.grid;
    int width = rta_width(g, band.incoherent);
    int groups = g->nLam / width;
    int count = threads > 1 && groups > 1 ? rta_workers(threads, groups) : 1;
    rta_work work = { band, width, count };
    int valid = threads > 0 && g->nLam >= 0 && valid_rta_inputs(band.pol, band.incoherent, g->N);
    if (valid && g->N > 0) {
        /* Each range reuses its own [n_re, n_im, d] scratch throughout. */
        size_t stride = sizeof(double) * 3;
        if ((size_t)g->N <= (size_t)-1 / stride / count)
            work.band.layers = (double *)malloc(stride * g->N * count);
        valid = work.band.layers != NULL;
    }
    if (!valid) {
        for (int o = 0; o < 3 * band.nPol; o++) fill_nan(band.out[o], g->nLam);
        return 0;
    }
    rta_execute(&work);
    return work.count;
}

TMM_EXPORT("tmm_rta_spectrum_polarized")
void tmm_rta_spectrum_polarized(const double *lambdas, int nLam,
                                const double *theta_deg, int nTheta, int pol,
                                const double *n0arr, const double *nsarr,
                                const double *matNK, const double *thick, int N,
                                double *outR, double *outT, double *outA) {
    const grid_layout g = { lambdas, nLam, theta_deg, nTheta, n0arr, nsarr, matNK, thick, N };
    double *out[3] = { outR, outT, outA };
    const rta_band band = { &g, NULL, pol, 1, out, NULL };
    rta_grid(band, 1);
}

TMM_EXPORT("tmm_rta_spectrum_mixed")
void tmm_rta_spectrum_mixed(const double *lambdas, int nLam,
                            const double *theta_deg, int nTheta,
                            const double *n0arr, const double *nsarr,
                            const double *matNK, const double *thick, int N,
                            const double *incoherent,
                            double *outRs, double *outTs, double *outAs,
                            double *outRp, double *outTp, double *outAp) {
    const grid_layout g = { lambdas, nLam, theta_deg, nTheta, n0arr, nsarr, matNK, thick, N };
    double *out[6] = { outRs, outTs, outAs, outRp, outTp, outAp };
    const rta_band band = { &g, incoherent, 0, 2, out, NULL };
    rta_grid(band, 1);
}

#if !defined(__wasm__) && !defined(__EMSCRIPTEN__)
TMM_NATIVE_EXPORT
int tmm_rta_spectrum_threaded(const double *lambdas, int nLam,
                              const double *theta_deg, int nTheta, int pol,
                              const double *n0arr, const double *nsarr,
                              const double *matNK, const double *thick, int N,
                              const double *incoherent, int threads,
                              double *outR, double *outT, double *outA,
                              double *outRp, double *outTp, double *outAp) {
    const grid_layout g = { lambdas, nLam, theta_deg, nTheta, n0arr, nsarr, matNK, thick, N };
    double *out[6] = { outR, outT, outA, outRp, outTp, outAp };
    const rta_band band = { &g, incoherent, pol == -1 ? 0 : pol, pol == -1 ? 2 : 1, out, NULL };
    return rta_grid(band, threads);
}
#endif

TMM_EXPORT("tmm_rta_spectrum")
void tmm_rta_spectrum(const double *lambdas, int nLam,
                      const double *theta_deg, int nTheta,
                      const double *n0arr, const double *nsarr,
                      const double *matNK, const double *thick, int N,
                      double *outRs, double *outTs, double *outAs,
                      double *outRp, double *outTp, double *outAp) {
    tmm_rta_spectrum_mixed(lambdas, nLam, theta_deg, nTheta, n0arr, nsarr, matNK, thick, N, NULL,
                           outRs, outTs, outAs, outRp, outTp, outAp);
}

#include "rta_prepared.h"

TMM_EXPORT("tmm_prepare_rta_spectrum")
prepared_spectrum *tmm_prepare_rta_spectrum(
    const double *lambdas, int nLam, const double *theta_deg, int nTheta,
    const double *n0arr, const double *nsarr, const double *matNK, int N,
    const double *incoherent) {
    const grid_layout g = { lambdas, nLam, theta_deg, nTheta, n0arr, nsarr, matNK, NULL, N };
    return prepared_snapshot(g, incoherent);
}

TMM_EXPORT("tmm_prepared_rta_spectrum_evaluate")
int tmm_prepared_rta_spectrum_evaluate(
    const prepared_spectrum *handle, const double *thick, int N, int threads,
    double *outRs, double *outTs, double *outAs,
    double *outRp, double *outTp, double *outAp) {
    double *out[6] = { outRs, outTs, outAs, outRp, outTp, outAp };
    return prepared_evaluate(handle, thick, N, threads, out);
}

TMM_EXPORT("tmm_prepared_rta_spectrum_free")
void tmm_prepared_rta_spectrum_free(prepared_spectrum *handle) {
    if (!handle) return;
    free(handle->storage);
    free(handle);
}
