/* C entry points, input sizes and scratch ownership. The solver works with
 * the same scaled products and grid requests as the power Jacobian. */
#include "ellipsometry.h"

static int ellipsometry_dimensions(int samples, int N) {
    /* All buffer lengths fit int offsets in doubles and size_t in bytes. */
    const size_t limit = SIZE_MAX / sizeof(double) < INT_MAX ? SIZE_MAX / sizeof(double) : INT_MAX;
    if (N < 0 || samples <= 0 || (size_t)samples > limit / 2) return 0;
    return (size_t)N <= limit / 3 && (size_t)N <= limit / 2 / samples;
}

static int ellipsometry_output_valid(ellipsometry_output out, int slopes) {
    if (out.convention != 0 && out.convention != 1) return 0;
    return !slopes || (out.dPsiDd && out.dDeltaDd);
}

static void ellipsometry_point(deriv_request q, ellipsometry_output out, int jacobian) {
    if (!out.base) return;
    if (!ellipsometry_dimensions(1, q.N)) {
        fill_nan(out.base, 2);
        return;
    }
    int slopes = jacobian && q.N > 0;
    deriv_stack scratch;
    int valid = ellipsometry_output_valid(out, slopes) && (!q.N || q.layers);
    if (!valid || (slopes && !deriv_stack_alloc(q.N, &scratch))) {
        ellipsometry_nan(out, 1, q.N);
        return;
    }
    ellipsometry_at(q, slopes ? &scratch : NULL, out);
    if (slopes) deriv_stack_free(&scratch);
}

TMM_EXPORT("tmm_ellipsometry")
void tmm_ellipsometry(double lambda_nm, double theta_deg, int convention,
                      double n0_re, double n0_im, double ns_re, double ns_im,
                      const double *layers, int N, double *base) {
    deriv_request q = { lambda_nm, theta_deg, 0, { n0_re, n0_im }, { ns_re, ns_im }, layers, N };
    ellipsometry_output out = { convention, base, NULL, NULL };
    ellipsometry_point(q, out, 0);
}

TMM_EXPORT("tmm_ellipsometry_jacobian")
void tmm_ellipsometry_jacobian(double lambda_nm, double theta_deg, int convention,
                               double n0_re, double n0_im, double ns_re, double ns_im,
                               const double *layers, int N,
                               double *dPsiDd, double *dDeltaDd, double *base) {
    deriv_request q = { lambda_nm, theta_deg, 0, { n0_re, n0_im }, { ns_re, ns_im }, layers, N };
    ellipsometry_output out = { convention, base, dPsiDd, dDeltaDd };
    ellipsometry_point(q, out, 1);
}

static int ellipsometry_grid_inputs(const grid_layout *g) {
    if (g->nTheta != 1 && g->nTheta != g->nLam) return 0;
    if (!g->lambdas || !g->theta_deg || !g->n0arr || !g->nsarr) return 0;
    return !g->N || (g->matNK && g->thick);
}

static void ellipsometry_grid(const grid_layout *g, ellipsometry_output out, int jacobian) {
    int N = g->N, samples = g->nLam;
    if (!out.base || !ellipsometry_dimensions(samples, N)) return;
    int slopes = jacobian && N > 0;
    int valid = ellipsometry_output_valid(out, slopes) && ellipsometry_grid_inputs(g);
    deriv_stack scratch;
    double *layers = valid && N ? (double *)malloc(sizeof(double) * 3 * N) : NULL;
    if (!valid || (N && !layers) || (slopes && !deriv_stack_alloc(N, &scratch))) {
        free(layers);
        ellipsometry_nan(out, samples, N * samples);
        return;
    }
    for (int li = 0; li < samples; li++) {
        deriv_request q = grid_request(g, 0, li, layers);
        ellipsometry_at(q, slopes ? &scratch : NULL, out);
        out.base += 2;
        if (slopes) {
            out.dPsiDd += N;
            out.dDeltaDd += N;
        }
    }
    if (slopes) deriv_stack_free(&scratch);
    free(layers);
}

TMM_EXPORT("tmm_ellipsometry_spectrum")
void tmm_ellipsometry_spectrum(const double *lambdas, int nLam,
                               const double *theta_deg, int nTheta, int convention,
                               const double *n0arr, const double *nsarr,
                               const double *matNK, const double *thick, int N, double *base) {
    const grid_layout g = { lambdas, nLam, theta_deg, nTheta, n0arr, nsarr, matNK, thick, N };
    ellipsometry_output out = { convention, base, NULL, NULL };
    ellipsometry_grid(&g, out, 0);
}

TMM_EXPORT("tmm_ellipsometry_jacobian_spectrum")
void tmm_ellipsometry_jacobian_spectrum(const double *lambdas, int nLam,
                                        const double *theta_deg, int nTheta, int convention,
                                        const double *n0arr, const double *nsarr,
                                        const double *matNK, const double *thick, int N,
                                        double *dPsiDd, double *dDeltaDd, double *base) {
    const grid_layout g = { lambdas, nLam, theta_deg, nTheta, n0arr, nsarr, matNK, thick, N };
    ellipsometry_output out = { convention, base, dPsiDd, dDeltaDd };
    ellipsometry_grid(&g, out, 1);
}
