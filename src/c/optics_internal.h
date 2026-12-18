/* Boundaries and forward product shared by coefficients, fields and ellipsometry. */
#ifndef TMM_OPTICS_INTERNAL_H
#define TMM_OPTICS_INTERNAL_H

#include "tmm_internal.h"

typedef struct {
    double lambda_nm;
    int pol;
    incidence_t a;
    cx n0, cos0, eta0;
    vec2 substrate;
} optics_ray;

static inline optics_ray optics_boundaries(double lambda_nm, double theta_deg, int pol, cx n0, cx ns) {
    incidence_t a = incidence(theta_deg);
    cx cos0 = incidentCosTheta(n0, a);
    optics_ray ray = { lambda_nm, pol, a, n0, cos0, layerAdmittance(n0, cos0, pol),
                       substrateVector(ns, snellCosTheta(n0, a, ns), pol) };
    return ray;
}

/* Coefficients and ellipsometry share the same forward product. Reflection
 * alone needs neither the transmission denominator nor its absolute scale. */
static inline cx optics_reflection(const optics_ray *ray, const double *layers, int N,
                                   cx *den, double *logScale) {
    mat2 M = { {1, 0}, {0, 0}, {0, 0}, {1, 0} };
    if (logScale) *logScale = 0.0;
    for (int i = 0; i < N; i++) {
        double d = layers[3 * i + 2];
        if (!(d > 0.0)) continue;
        cx n = cmk(layers[3 * i], layers[3 * i + 1]);
        cx cosine = snellCosTheta(ray->n0, ray->a, n);
        M = matmul(M, layerMatrix(n, d, ray->lambda_nm, cosine, ray->pol));
        double scale = rescaleMatrix(&M);
        if (logScale) *logScale += layerLogScale(n, d, ray->lambda_nm, cosine) + scale;
    }
    vec2 bc = cmatvec(M, ray->substrate);
    cx eta0B = cmul(ray->eta0, bc.x);
    cx denominator = cadd(eta0B, bc.y);
    if (den) *den = denominator;
    return cdiv(csub(eta0B, bc.y), denominator);
}

#endif
