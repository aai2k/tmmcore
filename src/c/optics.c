/*
 * Complex coefficients, interface admittances and electric fields for a
 * coherent stack. Macleod, Thin-Film Optical Filters, 5th ed., Eqs. 2.113
 * (p. 42) and 2.123-2.125 (p. 45), and the amplitude t on p. 46.
 */

#include "tmm_internal.h"
#include <limits.h>
#include <stdint.h>

/* Buffer offsets fit both an int in doubles and a size_t in bytes. */
#define OPTICS_MAX_DOUBLES (SIZE_MAX / sizeof(double) < INT_MAX ? SIZE_MAX / sizeof(double) : INT_MAX)

static int optics_inputs(int pol, const double *layers, int N) {
    if (pol != 0 && pol != 1) return 0;
    if (N < 0 || (size_t)N > OPTICS_MAX_DOUBLES / 3) return 0;
    return N == 0 || layers != NULL;
}

static int active_layers(const double *layers, int N) {
    int active = 0;
    for (int i = 0; i < N; i++) active += layers[3 * i + 2] > 0.0;
    return active;
}

static void optics_pair(double *out, cx z) {
    out[0] = z.re;
    out[1] = z.im;
}

typedef struct {
    double lambda_nm;
    int pol;
    incidence_t a;
    cx n0, cos0, eta0;
    vec2 substrate;
} optics_ray;

static optics_ray optics_boundaries(double lambda_nm, double theta_deg, int pol, cx n0, cx ns) {
    incidence_t a = incidence(theta_deg);
    cx cos0 = incidentCosTheta(n0, a);
    optics_ray ray = { lambda_nm, pol, a, n0, cos0, layerAdmittance(n0, cos0, pol),
                       substrateVector(ns, snellCosTheta(n0, a, ns), pol) };
    return ray;
}

TMM_EXPORT("tmm_coefficients")
void tmm_coefficients(double lambda_nm, double theta_deg, int pol,
                      double n0_re, double n0_im, double ns_re, double ns_im,
                      const double *layers, int N, double *out) {
    if (!out) return;
    if (!optics_inputs(pol, layers, N)) {
        fill_nan(out, 10);
        return;
    }
    optics_ray ray = optics_boundaries(lambda_nm, theta_deg, pol, cmk(n0_re, n0_im), cmk(ns_re, ns_im));
    mat2 M = { {1, 0}, {0, 0}, {0, 0}, {1, 0} };
    double logScale = 0.0;
    for (int i = 0; i < N; i++) {
        double d = layers[3 * i + 2];
        if (!(d > 0.0)) continue;
        cx n = cmk(layers[3 * i], layers[3 * i + 1]);
        cx cosine = snellCosTheta(ray.n0, ray.a, n);
        M = matmul(M, layerMatrix(n, d, lambda_nm, cosine, pol));
        logScale += layerLogScale(n, d, lambda_nm, cosine) + rescaleMatrix(&M);
    }

    vec2 bc = cmatvec(M, ray.substrate);
    cx eta0B = cmul(ray.eta0, bc.x);
    cx den = cadd(eta0B, bc.y);
    cx r = cdiv(csub(eta0B, bc.y), den);
    cx t = cmul(cdiv(cmul(cmk(2.0, 0.0), ray.eta0), den), ray.substrate.x);
    double R = cabs2(r);
    double T = transmittedFlux(ray.substrate) / ray.eta0.re * cabs2(t) * exp(-2.0 * logScale);
    if (T < 0.0) T = 0.0;
    double A = layerAbsorptance(R, T, ray.eta0, r);
    /* Retain both scales so t keeps its phase even when the transmitted
     * amplitude through many thin absorbing layers underflows. */
    optics_pair(out, r);
    optics_pair(out + 2, t);
    out[4] = logScale;
    optics_pair(out + 5, ray.eta0);
    out[7] = R;
    out[8] = T;
    out[9] = A < 0.0 ? 0.0 : A;
}

/* [E, H] is the tangential field at the front of the remaining stack.
 * The physical vector has an additional common factor exp(logScale). */
typedef struct { vec2 eh; double logScale; } optical_field;

static optical_field through_layer(const optics_ray *ray, optical_field back, cx n, cx cosine, double d) {
    mat2 m = layerMatrix(n, d, ray->lambda_nm, cosine, ray->pol);
    vec2 v = cmatvec(m, back.eh);
    double logScale = back.logScale + layerLogScale(n, d, ray->lambda_nm, cosine);
    double peak = fmax(fmax(fabs(v.x.re), fabs(v.x.im)), fmax(fabs(v.y.re), fabs(v.y.im)));
    if (peak > MATRIX_RESCALE_THRESHOLD) {
        double inv = 1.0 / peak;
        v.x = cmk(v.x.re * inv, v.x.im * inv);
        v.y = cmk(v.y.re * inv, v.y.im * inv);
        logScale += log(peak);
    }
    optical_field field = { v, logScale };
    return field;
}

/* The common field scale cancels from Y = H / E (Macleod, p. 66).
 * A pole at the exact critical angle in p has no finite admittance. */
TMM_EXPORT("tmm_interface_admittances")
int tmm_interface_admittances(double lambda_nm, double theta_deg, int pol,
                              double n0_re, double n0_im, double ns_re, double ns_im,
                              const double *layers, int N, double *out) {
    if (!out || !optics_inputs(pol, layers, N)) return -1;
    int active = active_layers(layers, N);
    if ((size_t)active > (OPTICS_MAX_DOUBLES - 6) / 6) return -1;
    cx n0 = cmk(n0_re, n0_im);
    optics_ray ray = optics_boundaries(lambda_nm, theta_deg, pol, n0, cmk(ns_re, ns_im));
    optical_field field = { ray.substrate, 0.0 };
    cx etaS = cdiv(field.eh.y, field.eh.x);
    double *interfaces = out + 4;
    double *films = interfaces + 2 * (active + 1);
    optics_pair(out, ray.eta0);
    optics_pair(out + 2, etaS);
    optics_pair(interfaces + 2 * active, etaS);
    int k = active;
    for (int i = N - 1; i >= 0; i--) {
        double d = layers[3 * i + 2];
        if (!(d > 0.0)) continue;
        cx n = cmk(layers[3 * i], layers[3 * i + 1]);
        cx cosine = snellCosTheta(n0, ray.a, n);
        field = through_layer(&ray, field, n, cosine, d);
        k--;
        optics_pair(interfaces + 2 * k, cdiv(field.eh.y, field.eh.x));
        optics_pair(films + 4 * k, layerAdmittance(n, cosine, pol));
        cx delta = cmul(cmul(n, cmk((2.0 * PI / lambda_nm) * d, 0.0)), cosine);
        optics_pair(films + 4 * k + 2, delta);
    }
    return active;
}

typedef struct {
    double *z, *e2, *tangential, *normal, *bounds;
    double invariant, scale, frontLog;
} field_profile;

/* Normalise against the incident field (Macleod, Eq. 3.6, p. 72). In p
 * the incident tangential amplitude is cos(theta0) times the full one. */
static void field_normalization(field_profile *profile, const optics_ray *ray, const double *layers, int N) {
    optical_field front = { ray->substrate, 0.0 };
    for (int i = N - 1; i >= 0; i--) {
        double d = layers[3 * i + 2];
        if (!(d > 0.0)) continue;
        cx n = cmk(layers[3 * i], layers[3 * i + 1]);
        front = through_layer(ray, front, n, snellCosTheta(ray->n0, ray->a, n), d);
    }
    cx den = cadd(cmul(ray->eta0, front.eh.x), front.eh.y);
    cx t = cdiv(cmul(cmk(2.0, 0.0), ray->eta0), den);
    profile->invariant = ray->pol ? ray->n0.re * ray->a.sin0.re : 0.0;
    profile->scale = cabs2(t) * (ray->pol ? cabs2(ray->cos0) : 1.0);
    profile->frontLog = front.logScale;
}

/* For p, E_normal = (q / n^2) H with q = Re(n0) sin(theta0).
 * The squared semi-major axis of the field ellipse is
 * (|Et|^2 + |En|^2 + |Et^2 + En^2|) / 2. */
static void field_sample(field_profile *profile, int i, double z, optical_field field, cx n) {
    double factor = exp(field.logScale - profile->frontLog);
    cx et = cmk(field.eh.x.re * factor, field.eh.x.im * factor);
    cx en = cmk(0.0, 0.0);
    if (profile->invariant != 0.0) {
        cx h = cmk(field.eh.y.re * factor, field.eh.y.im * factor);
        en = cmul(cdiv(cmk(profile->invariant, 0.0), cmul(n, n)), h);
    }
    double t = cabs2(et), normal = cabs2(en), total = t;
    if (normal != 0.0) {
        cx sum = cadd(cmul(et, et), cmul(en, en));
        total = (t + normal + hypot(sum.re, sum.im)) / 2.0;
    }
    profile->z[i] = z;
    profile->e2[i] = total * profile->scale;
    profile->tangential[i] = t * profile->scale;
    profile->normal[i] = normal * profile->scale;
}

/* Walk from the substrate again, so only one field vector is needed. A
 * shared interface belongs to the layer on its incident side. */
static void sample_layers(field_profile *profile, const optics_ray *ray, const double *layers, int N, int intervals) {
    int k = 0;
    profile->bounds[0] = 0.0;
    for (int i = 0; i < N; i++) {
        double d = layers[3 * i + 2];
        if (d > 0.0) {
            profile->bounds[k + 1] = profile->bounds[k] + d;
            k++;
        }
    }
    optical_field back = { ray->substrate, 0.0 };
    for (int i = N - 1; i >= 0; i--) {
        double d = layers[3 * i + 2];
        if (!(d > 0.0)) continue;
        cx n = cmk(layers[3 * i], layers[3 * i + 1]);
        cx cosine = snellCosTheta(ray->n0, ray->a, n);
        k--;
        for (int p = k == 0 ? 0 : 1; p <= intervals; p++) {
            double into = ((double)p / intervals) * d;
            double remaining = d - into;
            optical_field sample = remaining < 1e-10 ? back : through_layer(ray, back, n, cosine, remaining);
            field_sample(profile, k * intervals + p, profile->bounds[k] + into, sample, n);
        }
        back = through_layer(ray, back, n, cosine, d);
    }
}

TMM_EXPORT("tmm_field_profile")
int tmm_field_profile(double lambda_nm, double theta_deg, int pol,
                      double n0_re, double n0_im, double ns_re, double ns_im,
                      const double *layers, int N, int pointsPerLayer, double *out) {
    if (!out || !optics_inputs(pol, layers, N)) return -1;
    int active = active_layers(layers, N);
    int intervals = pointsPerLayer < 2 ? 2 : pointsPerLayer;
    if ((size_t)active > (OPTICS_MAX_DOUBLES - 5 - active) / 4 / intervals) return -1;
    int samples = 1 + active * intervals;
    cx ns = cmk(ns_re, ns_im);
    optics_ray ray = optics_boundaries(lambda_nm, theta_deg, pol, cmk(n0_re, n0_im), ns);
    field_profile profile = { out, out + samples, out + 2 * samples, out + 3 * samples, out + 4 * samples,
                              0.0, 0.0, 0.0 };
    field_normalization(&profile, &ray, layers, N);
    if (active == 0) {
        optical_field bare = { ray.substrate, 0.0 };
        profile.bounds[0] = 0.0;
        field_sample(&profile, 0, 0.0, bare, ns);
    } else {
        sample_layers(&profile, &ray, layers, N, intervals);
    }
    return active;
}
