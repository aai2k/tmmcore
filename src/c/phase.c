/*
 * phase.c : coefficient jets, phase, group delay, GDD and TOD of r and t, and their thickness
 * derivatives, at one wavelength and over a grid, from the characteristic
 * matrix carried in Taylor jets of angular frequency. Conventions are in
 * tmm_internal.h.
 */

#include "tmm_internal.h"
#include <stdint.h>

/* ── Jet-valued 2×2 matrices ─────────────────────────────────────────────── */

typedef struct { jet a, b, c, d; } jmat2;

static jmat2 jmatmul(jmat2 A, jmat2 B) {
    jmat2 M;
    M.a = jadd(jmul(A.a, B.a), jmul(A.b, B.c));
    M.b = jadd(jmul(A.a, B.b), jmul(A.b, B.d));
    M.c = jadd(jmul(A.c, B.a), jmul(A.d, B.c));
    M.d = jadd(jmul(A.c, B.b), jmul(A.d, B.d));
    return M;
}
static jmat2 jidentity(void) {
    jmat2 M;
    M.a = jconst(1.0, 0.0); M.b = jconst(0.0, 0.0);
    M.c = jconst(0.0, 0.0); M.d = jconst(1.0, 0.0);
    return M;
}
static jmat2 jzero(void) {
    jmat2 M;
    M.a = jconst(0.0, 0.0); M.b = jconst(0.0, 0.0);
    M.c = jconst(0.0, 0.0); M.d = jconst(0.0, 0.0);
    return M;
}
static void jmat_scale(jmat2 *M, double factor) {
    M->a = jscale(M->a, factor);
    M->b = jscale(M->b, factor);
    M->c = jscale(M->c, factor);
    M->d = jscale(M->d, factor);
}
/* The order-0 matrix controls overflow in the physical coefficient. Once
 * selected, one plain scalar rescales every jet order and cancels from r. */
static double jrescale(jmat2 *M, double threshold) {
    jet *e[4] = { &M->a, &M->b, &M->c, &M->d };
    double scale = 0.0;
    for (int i = 0; i < 4; i++) {
        scale = fmax(scale, fabs(e[i]->c[0].re));
        scale = fmax(scale, fabs(e[i]->c[0].im));
    }
    if (scale <= threshold) return 0.0;
    jmat_scale(M, 1.0 / scale);
    return log(scale);
}
static double jmatmag(jmat2 M) {
    jet *e[4] = { &M.a, &M.b, &M.c, &M.d };
    double magnitude = 0.0;
    for (int i = 0; i < 4; i++)
        for (int o = 0; o < JET_N; o++)
            magnitude = fmax(magnitude, fmax(fabs(e[i]->c[o].re), fabs(e[i]->c[o].im)));
    return magnitude;
}
/* Divides every order by a power of two, which is exact, when the largest part
 * at any order exceeds BINARY_RESCALE_LIMIT, and returns that power's exponent.
 * Mirrors rescaleMatrixBinary in phase.js. */
static int jrescale_binary(jmat2 *M) {
    double magnitude = jmatmag(*M);
    if (!(magnitude > BINARY_RESCALE_LIMIT) || isinf(magnitude)) return 0;
    int exponent = (int)floor(log2(magnitude));
    jmat_scale(M, ldexp(1.0, -exponent));
    return exponent;
}

static inline int jhas_imag(jet a) {
    for (int i = 0; i < JET_N; i++) if (a.c[i].im != 0.0) return 1;
    return 0;
}

/* Same real invariant Re(n0) sinθ0 as snellCosTheta, and the same choice of
 * form made on the values, in jet arithmetic. `cos0` is NULL when the incident
 * sine arrives as a jet, and then the form 1 − (a/n)² is used. Mirrors
 * snellCosine in phase.js. */
static inline jet jsnell_cos(jet n0, jet sin0, const jet *cos0, jet nj) {
    jet realIndex = jreal(n0);
    if (cos0) {
        double nr = n0.c[0].re;
        double nc = nr * cos0->c[0].re;
        double q = nc * nc;
        double room = nr * nr - 2.0 * q;
        if (room > 0.0 && fabs(cabs2(nj.c[0]) - nr * nr) < room) {
            jet m = jmul(jsub(nj, realIndex), jadd(nj, realIndex));
            if (m.c[0].re * m.c[0].re + m.c[0].im * m.c[0].im < room * room) {
                jet normal = jmul(realIndex, *cos0);
                return jsqrt_j(jdiv(jadd(m, jmul(normal, normal)), jmul(nj, nj)));
            }
        }
    }
    jet s = jdiv(jmul(realIndex, sin0), nj);
    return jsqrt_j(jsub(jconst(1.0, 0.0), jmul(s, s)));
}
/* cosθ0 of the incident medium: from the same real invariant as the layers
 * when the medium absorbs at any order, otherwise its own cosine, or
 * sqrt(1 − sin²θ0) from the sine jet when the caller supplied one. Mirrors
 * incidentCosine in phase.js. */
static inline jet jincident_cos(jet n0, jet incidentSine, const jet *cos0) {
    if (jhas_imag(n0)) return jsnell_cos(n0, incidentSine, cos0, n0);
    return cos0 ? *cos0 : jsqrt_j(jsub(jconst(1.0, 0.0), jmul(incidentSine, incidentSine)));
}
static inline jet jadmittance(jet n, jet cosv, int pol) {
    return (pol == 0) ? jmul(n, cosv) : jdiv(n, cosv);
}

/* |Im δ| − MAX_IM_DELTA where the bound held the phase, else 0; see
 * heldExcess in phase.js. */
static inline double jheld_excess(jet rawPhase, jet phase) {
    return rawPhase.c[0].im == phase.c[0].im ? 0.0 : fabs(rawPhase.c[0].im) - MAX_IM_DELTA;
}

static jmat2 jlayer_matrix(jet index, double thickness, jet wavelength, jet cosine, int pol,
                           double *excess) {
    jet rawPhase = jscale(jdiv(jmul(index, cosine), wavelength), 2.0 * PI * thickness);
    jet phase = jclampim(rawPhase, MAX_IM_DELTA);
    *excess = jheld_excess(rawPhase, phase);
    jet sine, cosinePhase;
    jsincos(phase, &sine, &cosinePhase);
    jet eta = jadmittance(index, cosine, pol);
    jet minusI = jconst(0.0, -1.0);
    jmat2 M;
    M.a = cosinePhase;
    M.b = jmul(minusI, jdiv(sine, eta));
    M.c = jmul(minusI, jmul(eta, sine));
    M.d = cosinePhase;
    return M;
}

/* The full phase derivative with the held sines and cosines is the derivative
 * of the held matrix times its factor, as in layerMatrixWithThicknessDerivative
 * in phase.js. */
static void jlayer_matrix_dd(jet index, double thickness, jet wavelength, jet cosine, int pol,
                             jmat2 *M, jmat2 *dM, double *excess) {
    jet phasePerUnit = jscale(jdiv(jmul(index, cosine), wavelength), 2.0 * PI);
    jet rawPhase = jscale(phasePerUnit, thickness);
    jet phase = jclampim(rawPhase, MAX_IM_DELTA);
    *excess = jheld_excess(rawPhase, phase);
    jet phaseDerivative = phasePerUnit;
    jet sine, cosinePhase;
    jsincos(phase, &sine, &cosinePhase);
    jet sineDerivative = jmul(cosinePhase, phaseDerivative);
    jet cosineDerivative = jscale(jmul(sine, phaseDerivative), -1.0);
    jet eta = jadmittance(index, cosine, pol);
    jet minusI = jconst(0.0, -1.0);
    M->a = cosinePhase;
    M->b = jmul(minusI, jdiv(sine, eta));
    M->c = jmul(minusI, jmul(eta, sine));
    M->d = cosinePhase;
    dM->a = cosineDerivative;
    dM->b = jmul(minusI, jdiv(sineDerivative, eta));
    dM->c = jmul(minusI, jmul(eta, sineDerivative));
    dM->d = cosineDerivative;
}

typedef struct { jet reflection, transmission, denominator; } jcoef;

/* Macleod, 5th ed., p. 45, Eqs. 2.123-2.125.
 * `transmissionScale` restores the factor a rescaled matrix gave up: it
 * cancels from r but not from t. */
static jcoef jcoef_from_matrix(jmat2 M, jet incidentEta, jet substrateEta, double transmissionScale) {
    jet boundaryB = jadd(M.a, jmul(M.b, substrateEta));
    jet boundaryC = jadd(M.c, jmul(M.d, substrateEta));
    jet incidentB = jmul(incidentEta, boundaryB);
    jcoef o;
    o.denominator = jadd(incidentB, boundaryC);
    o.reflection = jdiv(jsub(incidentB, boundaryC), o.denominator);
    o.transmission = jdiv(jscale(incidentEta, 2.0), o.denominator);
    if (transmissionScale != 1.0) o.transmission = jscale(o.transmission, transmissionScale);
    return o;
}

static void jcoef_thickness(jmat2 dMat, jcoef base, jet incidentEta, jet substrateEta,
                            jet *dReflection, jet *dTransmission) {
    jet dB = jadd(dMat.a, jmul(dMat.b, substrateEta));
    jet dC = jadd(dMat.c, jmul(dMat.d, substrateEta));
    jet dIncidentB = jmul(incidentEta, dB);
    jet dDenominator = jadd(dIncidentB, dC);
    jet dNumerator = jsub(dIncidentB, dC);
    *dReflection = jdiv(jsub(dNumerator, jmul(base.reflection, dDenominator)), base.denominator);
    *dTransmission = jscale(jdiv(jmul(base.transmission, dDenominator), base.denominator), -1.0);
}

/* ── Phase quantities from a coefficient jet ─────────────────────────────────
 * Writes [phaseRad, GD, GDD, TOD, |coefficient|²]; all NaN where the
 * coefficient is exactly zero and the phase is undefined.
 *
 *   GD  = Im(r'/r)
 *   GDD = Im(r''/r − (r'/r)²)
 *   TOD = Im(r'''/r − 3 r'r''/r² + 2 (r'/r)³)                Birge & Kärtner
 *
 * GD comes out in the reciprocal of the caller's ω unit, GDD in its square and
 * TOD in its cube. */

/* Logarithmic derivatives are unchanged by a common real divisor. Keep the
 * squared denominator in range, even for an arbitrary caller-supplied jet. */
static double jphase_divisor(cx value) {
    if (!isfinite(value.re) || !isfinite(value.im)) return 0.0;
    double m = fmax(fabs(value.re), fabs(value.im));
    return m < 1e-100 || m > 1e100 ? m : 1.0;
}

static jet jcondition(jet a, double divisor) {
    /* A subnormal divisor can have an infinite reciprocal. */
    for (int i = 0; i < JET_N; i++) {
        a.c[i].re /= divisor;
        a.c[i].im /= divisor;
    }
    return a;
}

static double jphase_intensity(cx value, double logScale) {
    if (!(logScale > 0.0)) return cabs2(value);
    double m = fmax(fabs(value.re), fabs(value.im));
    if (m > 1e100 || logScale > 350.0) {
        /* Either square could leave double range before the factors cancel. */
        double amplitude = hypot(value.re / m, value.im / m) * exp(log(m) - logScale);
        return amplitude * amplitude;
    }
    return cabs2(value) * exp(-2.0 * logScale);
}

static void jphase(jet coefficient, double logScale, double *out5) {
    cx value = coefficient.c[0];
    double divisor = jphase_divisor(value);
    if (divisor == 0.0) {
        fill_nan(out5, 5);
        return;
    }
    cx d[4];
    if (divisor != 1.0) coefficient = jcondition(coefficient, divisor);
    jderivs(coefficient, d);
    cx inverse = cdiv(cmk(1.0, 0.0), d[0]);
    cx firstRatio  = cmul(d[1], inverse);
    cx secondRatio = cmul(d[2], inverse);
    cx thirdRatio  = cmul(d[3], inverse);
    cx squareFirst = cmk(firstRatio.re * firstRatio.re - firstRatio.im * firstRatio.im,
                         2.0 * firstRatio.re * firstRatio.im);
    cx firstTimesSecond = cmk(
        firstRatio.re * secondRatio.re - firstRatio.im * secondRatio.im,
        firstRatio.re * secondRatio.im + firstRatio.im * secondRatio.re);
    cx cubeFirst = cmk(squareFirst.re * firstRatio.re - squareFirst.im * firstRatio.im,
                       squareFirst.re * firstRatio.im + squareFirst.im * firstRatio.re);
    out5[0] = -atan2(value.im, value.re);
    out5[1] = firstRatio.im;
    out5[2] = secondRatio.im - squareFirst.im;
    out5[3] = thirdRatio.im - 3.0 * firstTimesSecond.im + 2.0 * cubeFirst.im;
    /* A real scale changes only the squared magnitude. */
    out5[4] = jphase_intensity(value, logScale);
}

/* d(ln c)/dd gives the phase derivative through its imaginary part
 * (negated for Macleod's sign) and d(ln |c|²)/dd through twice its real part. */
static void jphase_thickness(jet coefficient, jet derivative, size_t stride, double *out) {
    double divisor = jphase_divisor(coefficient.c[0]);
    if (divisor == 0.0) {
        for (size_t i = 0; i < 5; i++) out[i * stride] = NAN;
        return;
    }
    if (divisor != 1.0) {
        coefficient = jcondition(coefficient, divisor);
        derivative = jcondition(derivative, divisor);
    }
    cx dd[JET_N];
    jderivs(jdiv(derivative, coefficient), dd);
    out[0] = -dd[0].im * 180.0 / PI;
    out[stride] = dd[1].im;
    out[2 * stride] = dd[2].im;
    out[3 * stride] = dd[3].im;
    out[4 * stride] = 2.0 * dd[0].re;
}

TMM_EXPORT("tmm_coefficient_phase_dispersion")
void tmm_coefficient_phase_dispersion(const double *coefficientJet, double logScale, double *out5) {
    jphase(jread(coefficientJet), logScale, out5);
}

TMM_EXPORT("tmm_coefficient_phase_thickness_derivatives")
void tmm_coefficient_phase_thickness_derivatives(const double *coefficientJet,
                                                 const double *thicknessJets, int N, double *out5N) {
    if (N <= 0 || (size_t)N > SIZE_MAX / sizeof(jet)) return;
    jet coefficient = jread(coefficientJet);
    for (size_t k = 0; k < (size_t)N; k++) {
        jphase_thickness(coefficient, jread(thicknessJets + 8 * k), (size_t)N, out5N + k);
    }
}

/* The phase and coefficient calls use the same optical calculation.
 * Only the output layout differs. */
typedef struct { double *out, *deriv; int jets; } jresult;

static void jwrite_result(jresult result, jcoef coefficients, double transmissionLogScale,
                          jet incidentEta, jet substrateEta) {
    if (result.jets) {
        jwrite(result.out, coefficients.reflection);
        jwrite(result.out + 8, coefficients.transmission);
        result.out[16] = transmissionLogScale;
        jwrite(result.out + 17, incidentEta);
        jwrite(result.out + 25, substrateEta);
    } else {
        jphase(coefficients.reflection, 0.0, result.out);
        jphase(coefficients.transmission, transmissionLogScale, result.out + 5);
    }
}

/* ── Phase core: one wavelength, both coefficients ───────────────────────────
 * `sinJet` is the incident-side sine as a jet, for a stack embedded in a
 * dispersive medium at a fixed external angle; NULL uses the constant
 * sin(theta_deg). */

/* The incident sine as a jet and, at a fixed angle of incidence, the constant
 * cosθ0; `cosine` is NULL when the caller gave the sine as a jet. Mirrors
 * incidentAngle in phase.js. */
typedef struct { jet sine, cos0; const jet *cosine; } jangle;

static inline void jincidence(double theta_deg, const jet *sinJet, jangle *a) {
    if (sinJet) {
        a->sine = *sinJet;
        a->cosine = NULL;
    } else {
        a->sine = jconst(sin(theta_deg * PI / 180.0), 0.0);
        a->cos0 = jconst(cos(theta_deg * PI / 180.0), 0.0);
        a->cosine = &a->cos0;
    }
}

static void jphase_core(double lambda, double omega, double theta_deg, int pol,
                        jet n0, jet ns, const jet *layerN, const double *thick, int N,
                        const jet *sinJet, jresult result) {
    jet wavelength = jwavelength(lambda, omega);
    jangle angle;
    jincidence(theta_deg, sinJet, &angle);
    jet incidentEta = jadmittance(n0, jincident_cos(n0, angle.sine, angle.cosine), pol);
    jet substrateCosine = jsnell_cos(n0, angle.sine, angle.cosine, ns);
    jet substrateEta = jadmittance(ns, substrateCosine, pol);

    jmat2 M = jidentity();
    double logScale = 0.0, transmissionLogScale = 0.0;
    for (int k = 0; k < N; k++) {
        if (!(thick[k] > 0.0)) continue;
        jet cosine = jsnell_cos(n0, angle.sine, angle.cosine, layerN[k]);
        double excess;
        M = jmatmul(M, jlayer_matrix(layerN[k], thick[k], wavelength, cosine, pol, &excess));
        logScale += jrescale(&M, MATRIX_RESCALE_THRESHOLD);
        transmissionLogScale += excess;
    }
    /* The matrix was divided by exp(logScale). Keep that factor outside t
     * so that a deep product cannot round a nonzero transmission to zero. */
    transmissionLogScale += logScale;
    jcoef coefficients = jcoef_from_matrix(M, incidentEta, substrateEta, 1.0);
    jwrite_result(result, coefficients, transmissionLogScale, incidentEta, substrateEta);
}

/* ── Exported: batched phase dispersion over a wavelength grid ────────────────
 * One call evaluates the whole grid, amortizing the JS↔WASM boundary the same
 * way tmm_rta_spectrum does. Polarization is an argument rather than both-at-once,
 * because this kernel is an order of magnitude dearer per sample than the plain
 * spectrum and callers at normal incidence would pay twice for nothing.
 *
 * Memory layout (all f64, caller-owned):
 *   lambdas   : nLam
 *   theta_deg : nTheta, 1 or nLam
 *   n0jets    : nLam × 8               incident-medium index jet per λ
 *   nsjets    : nLam × 8               substrate index jet per λ
 *   matJets   : N × nLam × 8           per-layer index jet, layout [layer][λ]
 *   thick     : N
 *   omegas    : nLam                   angular frequency per λ; sets the unit
 *   sinJets   : nLam × 8, or NULL      incident sine as a jet; replaces θ
 *   out       : nLam × 10              [r: phaseRad,GD,GDD,TOD,|r|²][t: same] */

TMM_EXPORT("tmm_phase_spectrum")
void tmm_phase_spectrum(const double *lambdas, int nLam,
                        const double *theta_deg, int nTheta, int pol,
                        const double *n0jets, const double *nsjets,
                        const double *matJets, const double *thick, int N,
                        const double *omegas, const double *sinJets, double *out) {
    jet *layerN = (jet *)malloc(sizeof(jet) * (N > 0 ? N : 1));
    if (!layerN) { fill_nan(out, 10L * nLam); return; }
    for (int li = 0; li < nLam; li++) {
        for (int k = 0; k < N; k++) {
            long base = ((long)k * nLam + li) * 8;
            layerN[k] = jread(&matJets[base]);
        }
        jet sine;
        if (sinJets) sine = jread(&sinJets[8 * (long)li]);
        jresult result = { &out[10 * (long)li], NULL, 0 };
        jphase_core(lambdas[li], omegas[li], theta_at(theta_deg, nTheta, li), pol,
                    jread(&n0jets[8 * (long)li]), jread(&nsjets[8 * (long)li]),
                    layerN, thick, N, sinJets ? &sine : NULL, result);
    }
    free(layerN);
}

/* ── Exported: phase dispersion plus exact thickness derivatives ──────────────
 * Mirrors the phase Jacobian in phase.js, with the arguments of tmm_phase.
 * Frequency stays the Taylor variable, so each thickness derivative is itself
 * a third-order frequency jet.
 * Zero-thickness layers are retained so derivative indices line up with the
 * caller's design array. Negative and NaN thicknesses are skipped with a zero
 * derivative, matching the point evaluator's base result.
 *
 *   out   : 10        as tmm_phase
 *  deriv : 10 × N    [side][quantity][layer], side 0 = r, 1 = t,
 *                     quantity 0 = dPhaseDeg, 1 = dGD, 2 = dGDD, 3 = dTOD,
 *                     4 = d(ln |coefficient|²)/dd, the relative intensity
 *                     derivative, which the amplitude ratio in ellipsometry
 *                     needs and which costs nothing here: it is the real part
 *                     of the same logarithmic derivative the phase is the
 *                     imaginary part of
 *
 * The prefix and suffix products carry binary exponents, as in the derivative
 * kernels of derivatives.c, so opaque stacks whose products leave double range
 * still get their derivatives. */

/* Scratch for one wavelength of the phase Jacobian: per-layer matrices with
 * their thickness derivatives, and the prefix/suffix products with their
 * exponents. Allocated once per call by the entry points below, so the batched
 * one reuses it across the whole grid. */
typedef struct {
    jmat2 *layerM, *layerDM, *prefix, *suffix;
    int *prefixExp, *suffixExp;
} jphase_jacobian_scratch;

static void jphase_jacobian_free(jphase_jacobian_scratch s) {
    free(s.layerM); free(s.layerDM); free(s.prefix); free(s.suffix);
    free(s.prefixExp); free(s.suffixExp);
}

/* Returns 1, or 0 with nothing left allocated. */
static int jphase_jacobian_alloc(int N, jphase_jacobian_scratch *out) {
    if (N < 0 || (size_t)N >= SIZE_MAX / sizeof(jmat2)) return 0;
    size_t M = (N > 0 ? (size_t)N : 1), boundaries = (size_t)N + 1;
    jphase_jacobian_scratch s;
    s.layerM    = (jmat2 *)malloc(sizeof(jmat2) * M);
    s.layerDM   = (jmat2 *)malloc(sizeof(jmat2) * M);
    s.prefix    = (jmat2 *)malloc(sizeof(jmat2) * boundaries);
    s.suffix    = (jmat2 *)malloc(sizeof(jmat2) * boundaries);
    s.prefixExp = (int *)  malloc(sizeof(int) * boundaries);
    s.suffixExp = (int *)  malloc(sizeof(int) * boundaries);
    void *const blocks[] = { s.layerM, s.layerDM, s.prefix, s.suffix, s.prefixExp, s.suffixExp };
    if (!all_allocated(blocks, (int)(sizeof blocks / sizeof blocks[0]))) {
        jphase_jacobian_free(s);
        return 0;
    }
    *out = s;
    return 1;
}

/* One wavelength of the phase Jacobian; see tmm_phase_jacobian for the layout
 * of `out` and `deriv`. */
static void jphase_jacobian_core(double lambda, double omega, double theta_deg, int pol,
                                 jet n0, jet ns, const jet *layerN, const double *thick, int N,
                                 const jet *sinePtr, jresult result,
                                 jphase_jacobian_scratch s) {
    jmat2 *layerM = s.layerM, *layerDM = s.layerDM, *prefix = s.prefix, *suffix = s.suffix;
    int *prefixExp = s.prefixExp, *suffixExp = s.suffixExp;
    jet wavelength = jwavelength(lambda, omega);
    jangle angle;
    jincidence(theta_deg, sinePtr, &angle);
    jet incidentEta = jadmittance(n0, jincident_cos(n0, angle.sine, angle.cosine), pol);
    jet substrateCosine = jsnell_cos(n0, angle.sine, angle.cosine, ns);
    jet substrateEta = jadmittance(ns, substrateCosine, pol);

    double transmissionLogScale = 0.0;
    for (int k = 0; k < N; k++) {
        /* Match jphase_core's skip rule for invalid negative/NaN thicknesses,
         * while retaining the useful derivative of a zero-thickness layer. */
        if (!(thick[k] >= 0.0)) {
            layerM[k] = jidentity();
            layerDM[k] = jzero();
            continue;
        }
        jet cosine = jsnell_cos(n0, angle.sine, angle.cosine, layerN[k]);
        double excess;
        jlayer_matrix_dd(layerN[k], thick[k], wavelength, cosine, pol,
                         &layerM[k], &layerDM[k], &excess);
        transmissionLogScale += excess;
    }

    prefix[0] = jidentity();
    prefixExp[0] = 0;
    for (int k = 0; k < N; k++) {
        prefix[k + 1] = jmatmul(prefix[k], layerM[k]);
        prefixExp[k + 1] = prefixExp[k] + jrescale_binary(&prefix[k + 1]);
    }
    suffix[N] = jidentity();
    suffixExp[N] = 0;
    for (int k = N - 1; k >= 0; k--) {
        suffix[k] = jmatmul(layerM[k], suffix[k + 1]);
        suffixExp[k] = suffixExp[k + 1] + jrescale_binary(&suffix[k]);
    }

    int totalExp = prefixExp[N];
    /* Keep ordinary binary rescaling exact. Beyond the point evaluator's
     * matrix threshold retain the common scale of t and its derivatives. */
    double matrixLogScale = totalExp * log(2.0);
    int carry = matrixLogScale > log(MATRIX_RESCALE_THRESHOLD);
    if (carry) transmissionLogScale += matrixLogScale;
    jcoef coefficients = jcoef_from_matrix(prefix[N], incidentEta, substrateEta,
                                           carry ? 1.0 : ldexp(1.0, -totalExp));
    jwrite_result(result, coefficients, transmissionLogScale, incidentEta, substrateEta);

    for (int k = 0; k < N; k++) {
        jmat2 matrixDerivative = jmatmul(jmatmul(prefix[k], layerDM[k]), suffix[k + 1]);
        jmat_scale(&matrixDerivative, ldexp(1.0, prefixExp[k] + suffixExp[k + 1] - totalExp));
        jet dReflection, dTransmission;
        jcoef_thickness(matrixDerivative, coefficients, incidentEta, substrateEta,
                        &dReflection, &dTransmission);
        if (result.jets) {
            jwrite(result.deriv + 8 * (size_t)k, dReflection);
            jwrite(result.deriv + 8 * ((size_t)N + k), dTransmission);
        } else {
            jphase_thickness(coefficients.reflection, dReflection, N, result.deriv + k);
            jphase_thickness(coefficients.transmission, dTransmission, N, result.deriv + 5 * (size_t)N + k);
        }
    }
}

/* Index jets are 8 doubles each. The incident sine, when present, replaces
 * the angle. Omega is the angular frequency at lambda and sets the time unit. */
typedef struct {
    double lambda, theta_deg;
    int pol;
    const double *n0, *ns, *layers, *thick;
    int N;
    double omega;
    const double *sine;
} jpoint;

static size_t jresult_stride(jresult result) {
    if (!result.deriv) return 8; /* Only the input index jet scales with N. */
    return result.jets ? 16 : 10;
}

static void jresult_nan(jresult result, int N) {
    fill_nan(result.out, result.jets ? 33 : 10);
    if (!result.deriv) return;
    size_t stride = jresult_stride(result);
    for (int k = 0; k < N; k++) fill_nan(result.deriv + stride * k, (long)stride);
}

static void jphase_point(jpoint p, jresult result) {
    int N = p.N;
    size_t bytes = jresult_stride(result) * sizeof(double);
    if (N < 0 || (size_t)N > SIZE_MAX / bytes) {
        jresult_nan(result, 0);
        return;
    }
    jet *layerN = (jet *)malloc(sizeof(jet) * (N > 0 ? (size_t)N : 1));
    jphase_jacobian_scratch scratch;
    if (!layerN || (result.deriv && !jphase_jacobian_alloc(N, &scratch))) {
        free(layerN);
        jresult_nan(result, N);
        return;
    }
    for (int k = 0; k < N; k++) layerN[k] = jread(p.layers + 8 * (size_t)k);
    jet sine;
    const jet *sinJet = NULL;
    if (p.sine) {
        sine = jread(p.sine);
        sinJet = &sine;
    }
    if (result.deriv) {
        jphase_jacobian_core(p.lambda, p.omega, p.theta_deg, p.pol, jread(p.n0), jread(p.ns),
                             layerN, p.thick, N, sinJet, result, scratch);
        jphase_jacobian_free(scratch);
    } else {
        jphase_core(p.lambda, p.omega, p.theta_deg, p.pol, jread(p.n0), jread(p.ns),
                    layerN, p.thick, N, sinJet, result);
    }
    free(layerN);
}

TMM_EXPORT("tmm_phase")
void tmm_phase(double lambda, double theta_deg, int pol,
               const double *n0jet, const double *nsjet,
               const double *layerJets, const double *thick, int N,
               double omega, const double *sinJet, double *out) {
    jpoint p = { lambda, theta_deg, pol, n0jet, nsjet, layerJets, thick, N, omega, sinJet };
    jresult result = { out, NULL, 0 };
    jphase_point(p, result);
}

TMM_EXPORT("tmm_phase_jacobian")
void tmm_phase_jacobian(double lambda, double theta_deg, int pol,
                        const double *n0jet, const double *nsjet,
                        const double *layerJets, const double *thick, int N,
                        double omega, const double *sinJet, double *out, double *deriv) {
    jpoint p = { lambda, theta_deg, pol, n0jet, nsjet, layerJets, thick, N, omega, sinJet };
    jresult result = { out, deriv, 0 };
    jphase_point(p, result);
}

TMM_EXPORT("tmm_coefficient_jets")
void tmm_coefficient_jets(double lambda, double theta_deg, int pol,
                          const double *n0jet, const double *nsjet,
                          const double *layerJets, const double *thick, int N,
                          double omega, const double *sinJet, double *out33) {
    jpoint p = { lambda, theta_deg, pol, n0jet, nsjet, layerJets, thick, N, omega, sinJet };
    jresult result = { out33, NULL, 1 };
    jphase_point(p, result);
}

TMM_EXPORT("tmm_coefficient_thickness_jets")
void tmm_coefficient_thickness_jets(double lambda, double theta_deg, int pol,
                                    const double *n0jet, const double *nsjet,
                                    const double *layerJets, const double *thick, int N,
                                    double omega, const double *sinJet, double *out33, double *deriv16N) {
    jpoint p = { lambda, theta_deg, pol, n0jet, nsjet, layerJets, thick, N, omega, sinJet };
    jresult result = { out33, deriv16N, 1 };
    jphase_point(p, result);
}

/* ── Exported: batched phase Jacobian over a wavelength grid ─────────────────
 * tmm_phase_jacobian at every wavelength of a grid in one call, for a caller
 * fitting a whole measured spectrum of phase-derived quantities: ellipsometric
 * Ψ and Δ, or group delay. Inputs are laid out as for tmm_phase_spectrum.
 *
 *   out   : nLam × 10        as tmm_phase_spectrum
 *   deriv : nLam × 10 × N    per λ, the 10 × N block of tmm_phase_jacobian */

TMM_EXPORT("tmm_phase_jacobian_spectrum")
void tmm_phase_jacobian_spectrum(const double *lambdas, int nLam,
                                 const double *theta_deg, int nTheta, int pol,
                                 const double *n0jets, const double *nsjets,
                                 const double *matJets, const double *thick, int N,
                                 const double *omegas, const double *sinJets,
                                 double *out, double *deriv) {
    jet *layerN = (jet *)malloc(sizeof(jet) * (N > 0 ? N : 1));
    jphase_jacobian_scratch scratch;
    if (!layerN || !jphase_jacobian_alloc(N, &scratch)) {
        free(layerN);
        fill_nan(out, 10L * nLam); fill_nan(deriv, 10L * N * nLam);
        return;
    }
    for (int li = 0; li < nLam; li++) {
        for (int k = 0; k < N; k++) {
            long base = ((long)k * nLam + li) * 8;
            layerN[k] = jread(&matJets[base]);
        }
        jet sine;
        if (sinJets) sine = jread(&sinJets[8 * (long)li]);
        jresult result = { &out[10 * (long)li], &deriv[10L * N * li], 0 };
        jphase_jacobian_core(lambdas[li], omegas[li], theta_at(theta_deg, nTheta, li), pol,
                             jread(&n0jets[8 * (long)li]), jread(&nsjets[8 * (long)li]),
                             layerN, thick, N, sinJets ? &sine : NULL, result, scratch);
    }
    jphase_jacobian_free(scratch);
    free(layerN);
}

/* ── Exported: angular frequency of a vacuum wavelength ──────────────────────
 * ω = 2πc/λ in rad/fs for λ in nm, the default frequency of the phase calls,
 * which gives GD, GDD and TOD in fs, fs² and fs³. */

#define C_NM_PER_FS 299.792458

TMM_EXPORT("tmm_omega_from_lambda_nm")
void tmm_omega_from_lambda_nm(const double *lambda_nm, int count, double *out) {
    for (int i = 0; i < count; i++) out[i] = 2.0 * PI * C_NM_PER_FS / lambda_nm[i];
}
