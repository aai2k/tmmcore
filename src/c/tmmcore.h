/*
 * tmmcore.h : the calls of the tmmcore C kernel.
 *
 * Compile tmm_kernel.c, which includes the other sources, with any C99
 * compiler and link libm. The arguments and results of every call are in the
 * API reference, https://aai2k.github.io/tmmcore/api/
 *
 *   wavelengths and thicknesses in nm, angles in degrees from the normal
 *   the index n + ik, with k > 0 for absorbing media
 *   pol 0 = s, 1 = p
 *   every array double precision and allocated by the caller; an array of
 *   more than one dimension is flat and row-major, and a complex number is
 *   two doubles, [re, im]
 *
 * A call that cannot allocate its working memory writes NaN to its outputs,
 * except where its comment here says otherwise.
 */

#ifndef TMMCORE_H
#define TMMCORE_H

#ifdef __cplusplus
extern "C" {
#endif

/* R, T and A */

void tmm_rta(double lambda_nm, double theta_deg, int pol,
             double n0_re, double n0_im, double ns_re, double ns_im,
             const double *layers, int N, double *out);

/* Coherent optics at one wavelength, pol 0 (s) or 1 (p), with the layer
 * triples of tmm_rta. Only layers with d > 0 are active. Buffer lengths
 * in doubles must fit an int and their sizes in bytes must fit size_t. */

/* out[10]: r[2], t[2], transmission_log_scale, incident_admittance[2],
 * R, T, A. The physical transmission amplitude is t * exp(-log_scale).
 * An invalid polarization or input length gives ten NaNs. */
void tmm_coefficients(double lambda_nm, double theta_deg, int pol,
                      double n0_re, double n0_im, double ns_re, double ns_im,
                      const double *layers, int N, double *out);

/* Coherent reflection ellipsometry. Convention 0 (Reversed) uses
 * Delta = arg(-rp/rs) for tangential amplitudes. Convention 1 (Azzam)
 * negates Delta and its derivatives. Other values give all NaNs.
 * base[2] holds Psi in [0,90] and Delta in [0,360), both in degrees.
 * If one reflection is zero, Delta and both slope arrays are NaN.
 * If both are zero, Psi is also NaN. */
void tmm_ellipsometry(double lambda_nm, double theta_deg, int convention,
                      double n0_re, double n0_im, double ns_re, double ns_im,
                      const double *layers, int N, double *base);

/* Same inputs as tmm_rta_spectrum with convention after nTheta.
 * base holds nLam pairs [Psi, Delta] in wavelength order. */
void tmm_ellipsometry_spectrum(const double *lambdas, int nLam,
                               const double *theta_deg, int nTheta, int convention,
                               const double *n0arr, const double *nsarr,
                               const double *matNK, const double *thick, int N, double *base);

/* Same base values and two thickness Jacobians in degrees/nm. Delta
 * slopes follow the continuous phase through a wrap. Each array has N
 * entries per wavelength in [wavelength][layer] order. A layer of zero
 * thickness has its right derivative. Negative or NaN thickness gives
 * an absent layer with zero derivative. */
void tmm_ellipsometry_jacobian(double lambda_nm, double theta_deg, int convention,
                               double n0_re, double n0_im, double ns_re, double ns_im,
                               const double *layers, int N,
                               double *dPsiDd, double *dDeltaDd, double *base);

void tmm_ellipsometry_jacobian_spectrum(const double *lambdas, int nLam,
                                        const double *theta_deg, int nTheta, int convention,
                                        const double *n0arr, const double *nsarr,
                                        const double *matNK, const double *thick, int N,
                                        double *dPsiDd, double *dDeltaDd, double *base);

/* Returns the active layer count L or -1 on invalid input dimensions or
 * polarization. out[6 + 6*L]: incident and substrate admittances, L+1
 * interface admittances from front to substrate, then one admittance and
 * one unclamped phase thickness (rad) per active layer. All are complex. */
int tmm_interface_admittances(double lambda_nm, double theta_deg, int pol,
                              double n0_re, double n0_im, double ns_re, double ns_im,
                              const double *layers, int N, double *out);

/* Same return as tmm_interface_admittances. S = 1 + L*max(pointsPerLayer, 2).
 * out[4*S + L + 1]: four rows of S samples (depth in nm, squared semi-major
 * axis of the E ellipse, tangential and normal |E|^2), then L+1 layer
 * boundaries in nm. Unit incident amplitude gives tangential E of 1 in s
 * and cos(theta_0) in p. In an absorbing medium the incident p ellipse
 * can have e2 != 1. A shared boundary belongs to its incident-side layer. */
int tmm_field_profile(double lambda_nm, double theta_deg, int pol,
                      double n0_re, double n0_im, double ns_re, double ns_im,
                      const double *layers, int N, int pointsPerLayer, double *out);

void tmm_rta_spectrum(const double *lambdas, int nLam,
                      const double *theta_deg, int nTheta,
                      const double *n0arr, const double *nsarr,
                      const double *matNK, const double *thick, int N,
                      double *outRs, double *outTs, double *outAs,
                      double *outRp, double *outTp, double *outAp);

/* Coherent spectrum for one polarization. Any pol other than 0 (s) or 1
 * (p) makes all three output arrays NaN. */
void tmm_rta_spectrum_polarized(const double *lambdas, int nLam,
                                const double *theta_deg, int nTheta, int pol,
                                const double *n0arr, const double *nsarr,
                                const double *matNK, const double *thick, int N,
                                double *outR, double *outT, double *outA);

/* Same inputs and outputs, with an optional mask of N doubles in layer order.
 * 1 marks an incoherent layer, 0 a coherent one. NULL means all coherent.
 * Any other entry or a pol other than 0 or 1 makes every output NaN. */
void tmm_rta_mixed(double lambda_nm, double theta_deg, int pol,
                   double n0_re, double n0_im, double ns_re, double ns_im,
                   const double *layers, int N, const double *incoherent, double *out);

void tmm_rta_spectrum_mixed(const double *lambdas, int nLam,
                            const double *theta_deg, int nTheta,
                            const double *n0arr, const double *nsarr,
                            const double *matNK, const double *thick, int N,
                            const double *incoherent,
                            double *outRs, double *outTs, double *outAs,
                            double *outRp, double *outTp, double *outAp);

#if !defined(__wasm__) && !defined(__EMSCRIPTEN__)
/* Native only. Same layout as tmm_rta_spectrum_mixed. For pol = -1 write
 * s then p. For pol = 0 or 1 write R, T, A to the first three buffers and
 * pass NULL for the last three. All output arrays must be disjoint from
 * each other and the inputs. threads is a positive per-call limit, including
 * the caller. Returns the number of ranges used (1 on a serial build), or
 * 0 for an invalid count, polarization, mask or allocation failure.
 * Windows uses the system pool. On POSIX build with -DTMM_USE_PTHREADS
 * and compile and link with -pthread to enable parallel calls. */
int tmm_rta_spectrum_threaded(const double *lambdas, int nLam,
                              const double *theta_deg, int nTheta, int pol,
                              const double *n0arr, const double *nsarr,
                              const double *matNK, const double *thick, int N,
                              const double *incoherent, int threads,
                              double *outR, double *outT, double *outA,
                              double *outRp, double *outTp, double *outAp);
#endif

/* Reuse sampled materials for different layer thicknesses. The constructor
 * copies the spectrum inputs, including the optional layer mask. It returns
 * NULL on invalid dimensions, an invalid mask or allocation failure. */
typedef struct tmm_prepared_rta_spectrum tmm_prepared_rta_spectrum;

tmm_prepared_rta_spectrum *tmm_prepare_rta_spectrum(
    const double *lambdas, int nLam, const double *theta_deg, int nTheta,
    const double *n0arr, const double *nsarr, const double *matNK, int N,
    const double *incoherent);

/* Pass exactly N thicknesses in nm, incident side first. Six disjoint output
 * arrays of nLam doubles receive s then p, as in tmm_rta_spectrum. The handle
 * is read-only and can be evaluated concurrently with separate buffers.
 * threads limits the number of workers including the caller. Returns the
 * number of ranges used (one on serial builds), or 0 on failure. Bad arguments
 * leave outputs unchanged. Scratch allocation failure fills them with NaNs. */
int tmm_prepared_rta_spectrum_evaluate(
    const tmm_prepared_rta_spectrum *handle, const double *thick, int N, int threads,
    double *outRs, double *outTs, double *outAs,
    double *outRp, double *outTp, double *outAp);

/* Release after all evaluations finish. Passing NULL is harmless. */
void tmm_prepared_rta_spectrum_free(tmm_prepared_rta_spectrum *handle);

/* Thickness derivatives */

void tmm_jacobian(double lambda_nm, double theta_deg, int pol,
                  double n0_re, double n0_im, double ns_re, double ns_im,
                  const double *layers, int N,
                  double *dRdd, double *dTdd, double *dAdd, double *base);

void tmm_jacobian_spectrum(const double *lambdas, int nLam,
                           const double *theta_deg, int nTheta, int pol,
                           const double *n0arr, const double *nsarr,
                           const double *matNK, const double *thick, int N,
                           double *dRdd, double *dTdd, double *dAdd, double *base);

void tmm_hessian(double lambda_nm, double theta_deg, int pol,
                 double n0_re, double n0_im, double ns_re, double ns_im,
                 const double *layers, int N,
                 double *dRdd, double *dTdd, double *dAdd,
                 double *d2Rdd, double *d2Tdd, double *d2Add, double *base);

void tmm_hessian_spectrum(const double *lambdas, int nLam,
                          const double *theta_deg, int nTheta, int pol,
                          const double *n0arr, const double *nsarr,
                          const double *matNK, const double *thick, int N,
                          double *dRdd, double *dTdd, double *dAdd,
                          double *d2Rdd, double *d2Tdd, double *d2Add, double *base);

/* Needle scan */

void tmm_needle_scan(double lambda_nm, double theta_deg, int pol,
                     double n0_re, double n0_im, double ns_re, double ns_im,
                     const double *layers, int N,
                     const double *candNs, int nCand,
                     const double *fracs, int nFrac,
                     double *base, double *gaps, double *intra);

void tmm_needle_scan_spectrum(const double *lambdas, int nLam,
                              const double *theta_deg, int nTheta, int pol,
                              const double *n0arr, const double *nsarr,
                              const double *matNK, const double *thick, int N,
                              const double *candNK, int nCand,
                              const double *fracs, int nFrac,
                              double *base, double *gaps, double *intra);

/* Phase, GD, GDD and TOD. Every index is a jet of 8 doubles; sinJet and
 * sinJets may be NULL. */

void tmm_phase(double lambda, double theta_deg, int pol,
               const double *n0jet, const double *nsjet,
               const double *layerJets, const double *thick, int N,
               double omega, const double *sinJet, double *out);

void tmm_phase_spectrum(const double *lambdas, int nLam,
                        const double *theta_deg, int nTheta, int pol,
                        const double *n0jets, const double *nsjets,
                        const double *matJets, const double *thick, int N,
                        const double *omegas, const double *sinJets, double *out);

void tmm_phase_jacobian(double lambda, double theta_deg, int pol,
                        const double *n0jet, const double *nsjet,
                        const double *layerJets, const double *thick, int N,
                        double omega, const double *sinJet, double *out, double *deriv);

void tmm_phase_jacobian_spectrum(const double *lambdas, int nLam,
                                 const double *theta_deg, int nTheta, int pol,
                                 const double *n0jets, const double *nsjets,
                                 const double *matJets, const double *thick, int N,
                                 const double *omegas, const double *sinJets,
                                 double *out, double *deriv);

/* Coefficient jets at one wavelength, with the inputs of tmm_phase.
 * Each jet holds four complex Taylor coefficients in ascending order,
 * [f, f', f''/2!, f'''/3!], each complex value stored as [re, im].
 * out33 contains the reflection jet at 0, transmission jet at 8, transmission
 * log scale at 16, incident admittance jet at 17 and exit admittance jet at 25.
 * Multiply |t| by exp(-out33[16]) to restore attenuation in opaque layers.
 * deriv16N holds N reflection jets followed by N transmission jets, one
 * thickness derivative per layer in each group, with the same scale as t. */
void tmm_coefficient_jets(double lambda, double theta_deg, int pol,
                          const double *n0jet, const double *nsjet,
                          const double *layerJets, const double *thick, int N,
                          double omega, const double *sinJet, double *out33);

void tmm_coefficient_thickness_jets(double lambda, double theta_deg, int pol,
                                    const double *n0jet, const double *nsjet,
                                    const double *layerJets, const double *thick, int N,
                                    double omega, const double *sinJet, double *out33, double *deriv16N);

/* For reflection pass logScale = 0, for transmission use out33[16].
 * out5 = [phaseRad, GD, GDD, TOD, magnitudeSquared]. A zero coefficient
 * has undefined phase and yields five NaNs. */
void tmm_coefficient_phase_dispersion(const double *coefficientJet, double logScale, double *out5);

/* For one coefficient and its N thickness jets, out5N holds five rows
 * of N derivatives in layer order, for phase in degrees, GD, GDD, TOD,
 * and the natural log of the squared magnitude. */
void tmm_coefficient_phase_thickness_derivatives(const double *coefficientJet,
                                                 const double *thicknessJets, int N, double *out5N);

void tmm_omega_from_lambda_nm(const double *lambda_nm, int count, double *out);

/* Taylor-jet arithmetic. Each call applies one operation to `count` jets of
 * 8 doubles each; a real argument that goes with each jet is an array of
 * `count`. An output may be the same array as an input of its shape. */

void tmm_jet_constant(const double *value, const double *imaginary, int count, double *out);
void tmm_jet_from_derivatives(const double *derivatives, int count, double *out);
void tmm_jet_derivatives(const double *jets, int count, double *out);
void tmm_jet_add(const double *left, const double *right, int count, double *out);
void tmm_jet_subtract(const double *left, const double *right, int count, double *out);
void tmm_jet_scale(const double *jets, const double *scalar, int count, double *out);
void tmm_jet_multiply(const double *left, const double *right, int count, double *out);
void tmm_jet_reciprocal(const double *jets, int count, double *out);
void tmm_jet_divide(const double *numerator, const double *denominator, int count, double *out);
void tmm_jet_sqrt(const double *jets, int count, double *out);
void tmm_jet_exp(const double *jets, int count, double *out);
void tmm_jet_log(const double *jets, int count, double *out);
void tmm_jet_power(const double *jets, const double *exponent, int count, double *out);
void tmm_jet_sin_cos(const double *jets, int count, double *sine, double *cosine);
void tmm_jet_sin(const double *jets, int count, double *out);
void tmm_jet_cos(const double *jets, int count, double *out);
void tmm_jet_compose(const double *value, const double *derivatives, const double *x,
                     int count, double *out);
void tmm_wavelength_omega_jet(const double *wavelength, const double *omega, int count, double *out);
void tmm_jet_with_imaginary_part(const double *realJets, const double *imaginaryJets,
                                 int count, double *out);
void tmm_jet_real_part(const double *jets, int count, double *out);
void tmm_jet_clamp_real_minimum(const double *jets, const double *minimum, int count, double *out);
void tmm_jet_clamp_imaginary(const double *jets, const double *limit, int count, double *out);
void tmm_jet_is_finite(const double *jets, int count, int *out);

/* Monitoring and deposition */

void tmm_monitor_curve(double lambda_nm, double theta_deg,
                       double n0_re, double n0_im, double ns_re, double ns_im,
                       const double *base, int NB,
                       double ng_re, double ng_im,
                       const double *dArr, int nD,
                       double *outRs, double *outTs,
                       double *outRp, double *outTp,
                       double *outRrs, double *outRrp);

/* Returns 1, or 0 with the outputs untouched when it could not allocate its
 * working memory. */
int tmm_deposition_spectra(const double *lambdas, int nLam,
                           const double *theta_deg, int nTheta,
                           const double *n0arr, const double *nsarr,
                           const double *matNK, const double *thick, int N,
                           double *outRs, double *outTs,
                           double *outRp, double *outTp,
                           double *outRrs, double *outRrp);

/* A finished stack under a growing top layer. */
typedef struct tmm_growing_stack tmm_growing_stack;

/* Returns NULL when it could not allocate its memory. */
tmm_growing_stack *tmm_growing_stack_create(const double *lambdas, int nLam,
                                            const double *theta_deg, int nTheta,
                                            const double *n0arr, const double *nsarr,
                                            const double *matNK, const double *thick,
                                            int NB);

void tmm_growing_stack_set_top(tmm_growing_stack *h, const double *ngNK);

/* Returns 1, or 0 with the outputs untouched for a NULL handle, or for d > 0
 * before tmm_growing_stack_set_top. */
int tmm_growing_stack_sample(tmm_growing_stack *h, double d,
                             double *outRs, double *outTs,
                             double *outRp, double *outTp,
                             double *outRrs, double *outRrp);

void tmm_growing_stack_free(tmm_growing_stack *h);

#ifdef __cplusplus
}
#endif

#endif
