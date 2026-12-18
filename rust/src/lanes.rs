//! The grid call several wavelengths at a time: two per instruction on SSE2, four on AVX2 where
//! the processor has it (chosen at run time). Each lane holds one wavelength, and every lane does
//! the scalar code's additions, multiplications and divisions in the scalar code's order, so it
//! rounds as the scalar code does and a grid gives the numbers of its point calls bit for bit.
//! Transparent and absorbing layers share the same vector arithmetic for Snell's law and
//! phase thickness. The real trigonometric and hyperbolic functions run per wavelength.
//! Each layer shares its phase between s and p.
//!
//! A chunk with a layer at its critical angle in any lane, a case the scalar code treats apart,
//! is left to the scalar code.

use crate::Polarization;
use crate::arith::{Mat2, Vec2};
use crate::layer::{
    Incidence, MAX_IM_DELTA, admittance, at_critical_angle, incident_cos_theta, layer_phase,
    snell_cos_theta, substrate_vector,
};
use crate::spectrum::GridStack;
use crate::stack::{Coefficients, Product, finish};
use num_complex::Complex64;

/// The wavelengths of a grid from `start`, as a chunk sees them.
pub(crate) struct Chunk<'a> {
    pub wavelengths_nm: &'a [f64],
    pub angles_deg: &'a [f64],
    pub stack: &'a GridStack,
    pub start: usize,
}

impl Chunk<'_> {
    fn angle(&self, i: usize) -> f64 {
        if self.angles_deg.len() > 1 {
            self.angles_deg[i]
        } else {
            self.angles_deg[0]
        }
    }

    /// At normal incidence the cosine is one and both admittances equal the index
    /// (Macleod, 5th ed., p. 339, Eqs. 9.5-9.7). Keep the general arithmetic if
    /// Snell's divisor can vanish or multiplication and division can differ in
    /// the sign of a zero component.
    fn shared_normal(&self, width: usize) -> bool {
        let range = self.start..self.start + width;
        let ordinary = |indices: &[Complex64]| {
            indices[range.clone()]
                .iter()
                .all(|n| n.re > 0.0 && n.im.is_sign_positive() && n.norm_sqr() > 0.0)
        };
        range.clone().all(|i| self.angle(i) == 0.0)
            && ordinary(&self.stack.incident)
            && ordinary(&self.stack.substrate)
            && self.stack.layers.iter().all(|layer| ordinary(&layer.index))
    }
}

/// The requested coefficients of the wavelengths of `chunk` from its start, as many as the widest
/// lanes the processor has, or none where fewer wavelengths are left, the processor has no
/// lanes, or a layer is at its critical angle in a lane.
pub(crate) fn solve<const N: usize>(
    chunk: &Chunk<'_>,
    polarizations: [Polarization; N],
) -> Option<Vec<[Coefficients; N]>> {
    let left = chunk.wavelengths_nm.len() - chunk.start;
    if left >= avx2::W && std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: the processor has AVX2, checked above.
        return unsafe { avx2::chunk(chunk, polarizations) }.map(Vec::from);
    }
    if left >= sse2::W {
        // SAFETY: SSE2 is part of every x86_64 processor.
        return unsafe { sse2::chunk(chunk, polarizations) }.map(Vec::from);
    }
    None
}

/// The body of a chunk for one width of lanes. Expanded in a module that defines `W`, the vector
/// type `V` and its operations, all compiled for the module's target feature.
macro_rules! kernel {
    ($feature:literal) => {
        use super::*;

        /// Complex numbers, one per lane.
        #[derive(Clone, Copy)]
        struct C {
            re: V,
            im: V,
        }

        /// A 2x2 matrix of [`C`].
        #[derive(Clone, Copy)]
        struct M {
            a: C,
            b: C,
            c: C,
            d: C,
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn load_c(z: &[Complex64; W]) -> C {
            C {
                re: load(&core::array::from_fn(|l| z[l].re)),
                im: load(&core::array::from_fn(|l| z[l].im)),
            }
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn store_c(z: C) -> [Complex64; W] {
            let (re, im) = (store(z.re), store(z.im));
            core::array::from_fn(|l| Complex64::new(re[l], im[l]))
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn splat_c(z: Complex64) -> C {
            C {
                re: splat(z.re),
                im: splat(z.im),
            }
        }

        // The products and quotients of `num_complex` and of `arith::div`, term for term.
        #[inline]
        #[target_feature(enable = $feature)]
        fn mul_c(x: C, y: C) -> C {
            C {
                re: sub(mul(x.re, y.re), mul(x.im, y.im)),
                im: add(mul(x.re, y.im), mul(x.im, y.re)),
            }
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn add_c(x: C, y: C) -> C {
            C {
                re: add(x.re, y.re),
                im: add(x.im, y.im),
            }
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn div_c(a: C, b: C) -> C {
            let d = add(mul(b.re, b.re), mul(b.im, b.im));
            C {
                re: div(add(mul(a.re, b.re), mul(a.im, b.im)), d),
                im: div(sub(mul(a.im, b.re), mul(a.re, b.im)), d),
            }
        }

        // `Mat2::mul`, term for term.
        #[inline]
        #[target_feature(enable = $feature)]
        fn mul_m(s: M, o: M) -> M {
            M {
                a: add_c(mul_c(s.a, o.a), mul_c(s.b, o.c)),
                b: add_c(mul_c(s.a, o.b), mul_c(s.b, o.d)),
                c: add_c(mul_c(s.c, o.a), mul_c(s.d, o.c)),
                d: add_c(mul_c(s.c, o.b), mul_c(s.d, o.d)),
            }
        }

        // `layer::phase_matrix` from the cosine and sine of the phase thickness.
        #[inline]
        #[target_feature(enable = $feature)]
        fn phase_m(cos_d: C, sin_d: C, eta: C) -> M {
            let neg_i = splat_c(Complex64::new(0.0, -1.0));
            M {
                a: cos_d,
                b: mul_c(neg_i, div_c(sin_d, eta)),
                c: mul_c(neg_i, mul_c(eta, sin_d)),
                d: cos_d,
            }
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn identity() -> M {
            let (one, zero) = (
                splat_c(Complex64::new(1.0, 0.0)),
                splat_c(Complex64::new(0.0, 0.0)),
            );
            M {
                a: one,
                b: zero,
                c: zero,
                d: one,
            }
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn lane(m: &M, l: usize) -> Mat2 {
            let (a, b, c, d) = (store_c(m.a), store_c(m.b), store_c(m.c), store_c(m.d));
            Mat2 {
                a: a[l],
                b: b[l],
                c: c[l],
                d: d[l],
            }
        }

        /// `arith::rescale` in every lane: the largest real or imaginary part of each lane's
        /// matrix, taken in the scalar code's order, and the lanes past the threshold divided by
        /// it. Accumulate the log divisors only where a phase was held or a matrix rescaled.
        #[inline]
        #[target_feature(enable = $feature)]
        fn rescale(m: &mut M, scales: &mut [Product; W], excess: &[f64; W]) {
            let mut scale = splat(0.0);
            for z in [m.a, m.b, m.c, m.d] {
                // `f64::max` keeps the running value where the new one is not a number, as the
                // vector maximum does with its second operand.
                scale = max(abs(z.re), scale);
                scale = max(abs(z.im), scale);
            }
            let large = any_above(scale, crate::arith::RESCALE_THRESHOLD);
            if large || any_above(load(excess), 0.0) {
                accumulate_scales(m, scales, excess, large);
            }
        }

        #[cold]
        #[target_feature(enable = $feature)]
        fn accumulate_scales(m: &mut M, scales: &mut [Product; W], excess: &[f64; W], large: bool) {
            if !large {
                for l in 0..W {
                    scales[l].add_scales(excess[l], 0.0);
                }
                return;
            }
            let mut lanes: [Mat2; W] = core::array::from_fn(|l| lane(m, l));
            for l in 0..W {
                scales[l].add_scales(excess[l], crate::arith::rescale(&mut lanes[l]));
            }
            *m = M {
                a: load_c(&core::array::from_fn(|l| lanes[l].a)),
                b: load_c(&core::array::from_fn(|l| lanes[l].b)),
                c: load_c(&core::array::from_fn(|l| lanes[l].c)),
                d: load_c(&core::array::from_fn(|l| lanes[l].d)),
            };
        }

        struct Phase {
            cos_theta: C,
            cos_d: C,
            sin_d: C,
            excess: [f64; W],
        }

        /// Quantities shared by all layers at these wavelengths and angles of incidence.
        struct Rays {
            k0: V,
            transverse: C,
            nr2: V,
            room: V,
        }

        impl Rays {
            #[inline]
            #[target_feature(enable = $feature)]
            fn new(
                wavelengths: &[f64; W],
                n0: &[Complex64; W],
                incidence: &[Incidence; W],
            ) -> Self {
                let nr = load_c(n0).re;
                let nr2 = mul(nr, nr);
                let nc = mul(nr, load(&incidence.map(|a| a.cos0)));
                let zero = splat(0.0);
                Self {
                    k0: div(splat(2.0 * std::f64::consts::PI), load(wavelengths)),
                    transverse: mul_c(
                        C { re: nr, im: zero },
                        C {
                            re: load(&incidence.map(|a| a.sin0)),
                            im: zero,
                        },
                    ),
                    nr2,
                    room: sub(nr2, mul(splat(2.0), mul(nc, nc))),
                }
            }

            /// Macleod, 5th ed., pp. 33-34, Eqs. 2.85-2.86, conjugated for n + ik.
            /// Leave the grazing correction in `snell_cos_theta` where cancellation is possible.
            #[inline]
            #[target_feature(enable = $feature)]
            fn cosine(&self, n: C) -> Option<C> {
                if any_above(self.room, 0.0)
                    && !all_ge(
                        abs(sub(add(mul(n.re, n.re), mul(n.im, n.im)), self.nr2)),
                        self.room,
                    )
                {
                    return None;
                }
                let sin_theta = div_c(self.transverse, n);
                let square = mul_c(sin_theta, sin_theta);
                let re = sub(splat(1.0), square.re);
                let im = sub(splat(0.0), square.im);
                // For positive x, atan2(±0, x) is ±0. Keep its sign and both square
                // roots from arith::sqrt so the radius rounds exactly as at a point.
                if all_zero(im) && all_positive(re) {
                    return Some(C {
                        re: sqrt(sqrt(mul(re, re))),
                        im,
                    });
                }
                polar_root(re, im)
            }

            /// Phase thickness (Macleod, 5th ed., p. 337, Eq. 9.2).
            #[inline]
            #[target_feature(enable = $feature)]
            fn phase<const NORMAL: bool>(&self, n: C, thickness_nm: f64) -> Option<Phase> {
                let scale = mul(self.k0, splat(thickness_nm));
                let (cos_theta, delta) = if NORMAL {
                    // shared_normal excludes negative indices and signed negative zeros.
                    let delta = C {
                        re: mul(n.re, scale),
                        im: mul(n.im, scale),
                    };
                    (splat_c(crate::arith::ONE), delta)
                } else {
                    let cos_theta = self.cosine(n)?;
                    let scale = C {
                        re: scale,
                        im: splat(0.0),
                    };
                    (cos_theta, mul_c(mul_c(n, scale), cos_theta))
                };
                if !all_ge(splat(f64::MAX), abs(delta.re)) {
                    return None;
                }
                let phase = store(delta.re);
                let sin = load(&phase.map(f64::sin));
                let cos = load(&phase.map(f64::cos));
                let (ch, sh, excess) = if all_zero(delta.im) {
                    // cosh(±0) = 1 and sinh(±0) = ±0 in arith::cos_sin.
                    (splat(1.0), delta.im, [0.0; W])
                } else {
                    hyperbolic(delta.im)?
                };
                Some(Phase {
                    cos_theta,
                    cos_d: C {
                        re: mul(cos, ch),
                        im: mul(neg(sin), sh),
                    },
                    sin_d: C {
                        re: mul(sin, ch),
                        im: mul(cos, sh),
                    },
                    excess,
                })
            }
        }

        // Keep the lane-wise transcendental calls separate so the compiler can still
        // inline the common transparent phase into the matrix product loop.
        #[inline(never)]
        #[target_feature(enable = $feature)]
        fn polar_root(re: V, im: V) -> Option<C> {
            let radius = sqrt(sqrt(add(mul(re, re), mul(im, im))));
            if !all_positive(radius) {
                return None;
            }
            let (x, y) = (store(re), store(im));
            let half: [f64; W] = core::array::from_fn(|l| y[l].atan2(x[l]) / 2.0);
            Some(C {
                re: mul(radius, load(&half.map(f64::cos))),
                im: mul(radius, load(&half.map(f64::sin))),
            })
        }

        /// Same bound and omitted log scale as `layer_phase`, separately in each lane.
        #[inline(never)]
        #[target_feature(enable = $feature)]
        fn hyperbolic(im: V) -> Option<(V, V, [f64; W])> {
            if !all_ge(splat(f64::MAX), abs(im)) {
                return None;
            }
            let mut arg = im;
            let mut excess = [0.0; W];
            if any_above(abs(im), MAX_IM_DELTA) {
                let bound = splat(MAX_IM_DELTA);
                excess = store(max(sub(abs(im), bound), splat(0.0)));
                arg = max(neg(bound), min(bound, im));
            }
            let arg = store(arg);
            Some((load(&arg.map(f64::cosh)), load(&arg.map(f64::sinh)), excess))
        }

        #[inline]
        #[target_feature(enable = $feature)]
        fn general_phase<const NORMAL: bool>(
            n: &[Complex64; W],
            thickness_nm: f64,
            wavelengths: &[f64; W],
            n0: &[Complex64; W],
            incidence: &[Incidence; W],
        ) -> Option<Phase> {
            let mut cos_theta = [crate::arith::ONE; W];
            let mut cos_d = [crate::arith::ZERO; W];
            let mut sin_d = cos_d;
            let mut excess = [0.0; W];
            for l in 0..W {
                if !NORMAL {
                    cos_theta[l] = snell_cos_theta(n0[l], incidence[l], n[l]);
                    if at_critical_angle(cos_theta[l]) {
                        return None;
                    }
                }
                let (delta, held) = layer_phase(n[l], thickness_nm, wavelengths[l], cos_theta[l]);
                (cos_d[l], sin_d[l]) = crate::arith::cos_sin(delta);
                excess[l] = held;
            }
            Some(Phase {
                cos_theta: load_c(&cos_theta),
                cos_d: load_c(&cos_d),
                sin_d: load_c(&sin_d),
                excess,
            })
        }

        /// The requested coefficients of the `W` wavelengths of `chunk` from its start, or none
        /// where a layer is at its critical angle in a lane.
        #[target_feature(enable = $feature)]
        pub(super) fn chunk<const N: usize>(
            chunk: &Chunk<'_>,
            polarizations: [Polarization; N],
        ) -> Option<[[Coefficients; N]; W]> {
            if chunk.shared_normal(W) {
                let one = evaluate::<true, 1>(chunk, [polarizations[0]])?;
                Some(one.map(|[c]| [c; N]))
            } else {
                evaluate::<false, N>(chunk, polarizations)
            }
        }

        #[target_feature(enable = $feature)]
        fn evaluate<const NORMAL: bool, const N: usize>(
            chunk: &Chunk<'_>,
            polarizations: [Polarization; N],
        ) -> Option<[[Coefficients; N]; W]> {
            let at = |l: usize| chunk.start + l;
            let stack = chunk.stack;
            let wavelengths: [f64; W] = core::array::from_fn(|l| chunk.wavelengths_nm[at(l)]);
            let incidence: [Incidence; W] =
                core::array::from_fn(|l| Incidence::new(chunk.angle(at(l))));
            let n0: [Complex64; W] = core::array::from_fn(|l| stack.incident[at(l)]);
            let ns: [Complex64; W] = core::array::from_fn(|l| stack.substrate[at(l)]);
            let cosines: [(Complex64, Complex64); W] = core::array::from_fn(|l| {
                if NORMAL {
                    (crate::arith::ONE, crate::arith::ONE)
                } else {
                    (
                        incident_cos_theta(n0[l], incidence[l]),
                        snell_cos_theta(n0[l], incidence[l], ns[l]),
                    )
                }
            });
            let ends = polarizations.map(|pol| -> [(Complex64, Vec2); W] {
                core::array::from_fn(|l| {
                    let (cos0, cos_s) = cosines[l];
                    (
                        admittance(n0[l], cos0, pol),
                        substrate_vector(ns[l], cos_s, pol),
                    )
                })
            });
            let mut matrices = [identity(); N];
            let mut scales = [[Product::new(); W]; N];
            let rays = Rays::new(&wavelengths, &n0, &incidence);
            for layer in &stack.layers {
                let d = layer.thickness_nm;
                // Not positive, NaN included: the layer is absent.
                if d.is_nan() || d <= 0.0 {
                    continue;
                }
                let indices = core::array::from_fn(|l| layer.index[at(l)]);
                let n = load_c(&indices);
                let Phase {
                    cos_theta,
                    cos_d,
                    sin_d,
                    excess,
                } = rays.phase::<NORMAL>(n, d).or_else(|| {
                    general_phase::<NORMAL>(&indices, d, &wavelengths, &n0, &incidence)
                })?;
                // `layer::admittance`: n cos(theta) for s, n / cos(theta) for p.
                for p in 0..N {
                    let eta = match polarizations[p] {
                        _ if NORMAL => n,
                        Polarization::S => mul_c(n, cos_theta),
                        Polarization::P => div_c(n, cos_theta),
                    };
                    matrices[p] = mul_m(matrices[p], phase_m(cos_d, sin_d, eta));
                    rescale(&mut matrices[p], &mut scales[p], &excess);
                }
            }
            Some(core::array::from_fn(|l| {
                core::array::from_fn(|p| {
                    scales[p][l].m = lane(&matrices[p], l);
                    let (eta0, substrate) = ends[p][l];
                    finish(&scales[p][l], eta0, substrate)
                })
            }))
        }
    };
}

mod avx2 {
    use core::arch::x86_64::*;

    pub(super) const W: usize = 4;
    type V = __m256d;

    #[inline]
    #[target_feature(enable = "avx2")]
    fn splat(x: f64) -> V {
        _mm256_set1_pd(x)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn load(x: &[f64; W]) -> V {
        // SAFETY: four doubles are read from an array of four.
        unsafe { _mm256_loadu_pd(x.as_ptr()) }
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn store(v: V) -> [f64; W] {
        let mut out = [0.0; W];
        // SAFETY: four doubles are written to an array of four.
        unsafe { _mm256_storeu_pd(out.as_mut_ptr(), v) };
        out
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn add(a: V, b: V) -> V {
        _mm256_add_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn sub(a: V, b: V) -> V {
        _mm256_sub_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn mul(a: V, b: V) -> V {
        _mm256_mul_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn div(a: V, b: V) -> V {
        _mm256_div_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn abs(a: V) -> V {
        _mm256_andnot_pd(_mm256_set1_pd(-0.0), a)
    }

    /// The larger of each pair, `b` where either is not a number.
    #[inline]
    #[target_feature(enable = "avx2")]
    fn max(a: V, b: V) -> V {
        _mm256_max_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn min(a: V, b: V) -> V {
        _mm256_min_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn any_above(a: V, x: f64) -> bool {
        _mm256_movemask_pd(_mm256_cmp_pd::<_CMP_GT_OQ>(a, _mm256_set1_pd(x))) != 0
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn sqrt(a: V) -> V {
        _mm256_sqrt_pd(a)
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn neg(a: V) -> V {
        _mm256_xor_pd(a, splat(-0.0))
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn all_zero(a: V) -> bool {
        _mm256_movemask_pd(_mm256_cmp_pd::<_CMP_EQ_OQ>(a, splat(0.0))) == (1 << W) - 1
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn all_positive(a: V) -> bool {
        _mm256_movemask_pd(_mm256_cmp_pd::<_CMP_GT_OQ>(a, splat(0.0))) == (1 << W) - 1
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn all_ge(a: V, b: V) -> bool {
        _mm256_movemask_pd(_mm256_cmp_pd::<_CMP_GE_OQ>(a, b)) == (1 << W) - 1
    }

    kernel!("avx2");

    #[cfg(test)]
    #[target_feature(enable = "avx2")]
    fn check_phase() {
        let wavelengths = [425.0, 500.0, 575.0, 650.0];
        let incident = [Complex64::new(1.5, 0.0); W];
        let angles = [0.0, 30.0, 37.0, 89.999999].map(Incidence::new);
        let rays = Rays::new(&wavelengths, &incident, &angles);
        let mut film = [Complex64::new(2.2, 0.0); W];
        film[2].im = -0.0;
        let cut = incident[1].re * angles[1].sin0;
        let mut mixed = film;
        mixed[0].im = f64::MIN_POSITIVE;
        mixed[1] = Complex64::new(0.2, 3.0);
        mixed[2].im = 5e-4;
        let mut evanescent = mixed;
        evanescent[1] = Complex64::new(cut.next_down(), 0.0);
        let mut both_bounds = mixed;
        both_bounds[2].im = -3.0;
        for (indices, d) in [
            (film, 90.0),
            (mixed, 90.0),
            (mixed, 5000.0),
            (both_bounds, 5000.0),
            (evanescent, 90.0),
        ] {
            let phase = rays.phase::<false>(load_c(&indices), d).unwrap();
            let reference =
                general_phase::<false>(&indices, d, &wavelengths, &incident, &angles).unwrap();
            assert_eq!(
                phase.excess.map(f64::to_bits),
                reference.excess.map(f64::to_bits)
            );
            for (got, want) in [
                (phase.cos_theta, reference.cos_theta),
                (phase.cos_d, reference.cos_d),
                (phase.sin_d, reference.sin_d),
            ] {
                assert_eq!(
                    store(got.re).map(f64::to_bits),
                    store(want.re).map(f64::to_bits)
                );
                assert_eq!(
                    store(got.im).map(f64::to_bits),
                    store(want.im).map(f64::to_bits)
                );
            }
        }

        // A single critical or near-matched grazing lane must use the general phase.
        for (i, index) in [
            (1, Complex64::new(cut, 0.0)),
            (3, incident[3]),
            (3, Complex64::new(1.5, 1e-7)),
        ] {
            let mut mixed = film;
            mixed[i] = index;
            assert!(rays.phase::<false>(load_c(&mixed), 90.0).is_none());
        }
    }

    #[test]
    fn vector_phase_matches_general_phase_and_respects_its_limits() {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the AVX2 code is only called after the feature check.
            unsafe { check_phase() };
        }
    }
}

mod sse2 {
    use core::arch::x86_64::*;

    pub(super) const W: usize = 2;
    type V = __m128d;

    #[inline]
    #[target_feature(enable = "sse2")]
    fn splat(x: f64) -> V {
        _mm_set1_pd(x)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn load(x: &[f64; W]) -> V {
        // SAFETY: two doubles are read from an array of two.
        unsafe { _mm_loadu_pd(x.as_ptr()) }
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn store(v: V) -> [f64; W] {
        let mut out = [0.0; W];
        // SAFETY: two doubles are written to an array of two.
        unsafe { _mm_storeu_pd(out.as_mut_ptr(), v) };
        out
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn add(a: V, b: V) -> V {
        _mm_add_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn sub(a: V, b: V) -> V {
        _mm_sub_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn mul(a: V, b: V) -> V {
        _mm_mul_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn div(a: V, b: V) -> V {
        _mm_div_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn abs(a: V) -> V {
        _mm_andnot_pd(_mm_set1_pd(-0.0), a)
    }

    /// The larger of each pair, `b` where either is not a number.
    #[inline]
    #[target_feature(enable = "sse2")]
    fn max(a: V, b: V) -> V {
        _mm_max_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn min(a: V, b: V) -> V {
        _mm_min_pd(a, b)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn any_above(a: V, x: f64) -> bool {
        _mm_movemask_pd(_mm_cmpgt_pd(a, _mm_set1_pd(x))) != 0
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn sqrt(a: V) -> V {
        _mm_sqrt_pd(a)
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn neg(a: V) -> V {
        _mm_xor_pd(a, splat(-0.0))
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn all_zero(a: V) -> bool {
        _mm_movemask_pd(_mm_cmpeq_pd(a, splat(0.0))) == (1 << W) - 1
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn all_positive(a: V) -> bool {
        _mm_movemask_pd(_mm_cmpgt_pd(a, splat(0.0))) == (1 << W) - 1
    }

    #[inline]
    #[target_feature(enable = "sse2")]
    fn all_ge(a: V, b: V) -> bool {
        _mm_movemask_pd(_mm_cmpge_pd(a, b)) == (1 << W) - 1
    }

    kernel!("sse2");
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spectrum::{GridLayer, spectrum};
    use crate::stack::solve;

    /// Every number of a result, as bits, so that a difference in the last place shows.
    fn bits(c: &Coefficients) -> [u64; 10] {
        [
            c.reflection.re.to_bits(),
            c.reflection.im.to_bits(),
            c.transmission.re.to_bits(),
            c.transmission.im.to_bits(),
            c.transmission_log_scale.to_bits(),
            c.incident_admittance.re.to_bits(),
            c.incident_admittance.im.to_bits(),
            c.rta.reflectance.to_bits(),
            c.rta.transmittance.to_bits(),
            c.rta.absorptance.to_bits(),
        ]
    }

    fn point(chunk: &Chunk<'_>, i: usize, pol: Polarization) -> Coefficients {
        let stack = chunk.stack;
        let layers = stack.layers.iter().map(|l| (l.index[i], l.thickness_nm));
        solve(
            chunk.wavelengths_nm[i],
            chunk.angle(i),
            pol,
            stack.incident[i],
            stack.substrate[i],
            layers,
        )
    }

    /// Wavelengths, angles and the stack of one test case.
    type Case = (Vec<f64>, Vec<f64>, GridStack);

    /// s and p at each wavelength of a chunk.
    type Pairs = Vec<[Coefficients; 2]>;

    /// A grid of `n` wavelengths from 400 nm with indices that change along it.
    fn grid(n: usize, angles: Vec<f64>, n0: Complex64, layers: &[(f64, f64, f64)]) -> Case {
        let wavelengths: Vec<f64> = (0..n).map(|i| 400.0 + 37.5 * i as f64).collect();
        let along = |re: f64, im: f64| -> Vec<Complex64> {
            wavelengths
                .iter()
                .map(|w| Complex64::new(re + 2e3 / (w * w), im * (1.0 + 1e-3 * w)))
                .collect()
        };
        let stack = GridStack {
            incident: vec![n0; n],
            substrate: along(1.5, 1e-6),
            layers: layers
                .iter()
                .map(|&(re, im, d)| GridLayer {
                    index: along(re, im),
                    thickness_nm: d,
                })
                .collect(),
        };
        (wavelengths, angles, stack)
    }

    fn cases() -> Vec<(&'static str, Case)> {
        let air = Complex64::new(1.0, 0.0);
        let quarter: Vec<(f64, f64, f64)> = (0..12)
            .map(|i| {
                if i % 2 == 0 {
                    (2.3, 0.0, 60.0)
                } else {
                    (1.45, 0.0, 95.0)
                }
            })
            .collect();
        let mut singular = grid(5, vec![0.0], air, &quarter);
        singular.2.layers[1].index[2] = Complex64::new(f64::MIN_POSITIVE, 0.0);
        singular.2.substrate[3] = Complex64::new(0.0, 0.0);
        let mut opaque = grid(7, vec![0.0], air, &[(2.0, 0.0, 5000.0); 6]);
        for layer in &mut opaque.2.layers {
            layer.index[1].im = 1.0;
            layer.index[3].im = 0.7;
        }
        vec![
            (
                "dielectric stack, normal incidence",
                grid(9, vec![0.0], air, &quarter),
            ),
            (
                "an angle per wavelength, a metal layer",
                grid(
                    9,
                    (0..9).map(|i| 10.0 * i as f64).collect(),
                    air,
                    &[(2.1, 0.0, 80.0), (0.2, 3.0, 25.0), (1.4, 1e-4, 110.0)],
                ),
            ),
            (
                "absorbing incident medium",
                grid(
                    7,
                    vec![40.0],
                    Complex64::new(1.5, 0.01),
                    &[(2.0, 0.0, 70.0), (1.38, 0.0, 99.0)],
                ),
            ),
            (
                "evanescent layers past the critical angle",
                grid(
                    8,
                    vec![65.0],
                    Complex64::new(2.0, 0.0),
                    &[(1.0, 0.0, 300.0), (2.2, 0.0, 50.0), (1.1, 0.0, 900.0)],
                ),
            ),
            (
                "thick absorbing layers, held back and rescaled",
                grid(6, vec![20.0], air, &[(2.0, 1.0, 5000.0); 6]),
            ),
            (
                "absent layers",
                grid(
                    5,
                    vec![0.0],
                    air,
                    &[
                        (2.0, 0.0, 0.0),
                        (1.5, 0.0, 120.0),
                        (2.4, 0.0, f64::NAN),
                        (1.6, 0.0, -3.0),
                    ],
                ),
            ),
            (
                "normal incidence, absorbing incident medium and opaque layers",
                grid(
                    9,
                    vec![0.0, -0.0, 0.0, -0.0, 0.0, 0.0, 0.0, 0.001, 0.0],
                    Complex64::new(1.5, 0.01),
                    &[(2.0, 1.0, 5000.0); 6],
                ),
            ),
            (
                "signed zero in the incident admittance",
                grid(7, vec![-0.0], Complex64::new(1.0, -0.0), &quarter),
            ),
            ("Snell's divisor underflows or vanishes", singular),
            ("only some lanes held back or rescaled", opaque),
            (
                "transparent multilayer, oblique incidence",
                grid(13, vec![37.0], air, &quarter),
            ),
            (
                "absorbing films at grazing incidence",
                grid(
                    6,
                    vec![89.999999],
                    Complex64::new(1.5, 0.002),
                    &[(1.5, 1e-6, 20.0), (0.17, 3.8, 24.0), (1.5, 5e-4, 70.0)],
                ),
            ),
        ]
    }

    #[test]
    fn every_lane_is_its_point_call_bit_for_bit() {
        for (name, (wavelengths, angles, stack)) in cases() {
            for start in 0..wavelengths.len() {
                let chunk = Chunk {
                    wavelengths_nm: &wavelengths,
                    angles_deg: &angles,
                    stack: &stack,
                    start,
                };
                let left = wavelengths.len() - start;
                let mut widths: Vec<(usize, Option<Pairs>)> = Vec::new();
                let both = [Polarization::S, Polarization::P];
                if left >= sse2::W {
                    // SAFETY: SSE2 is part of every x86_64 processor.
                    widths.push((sse2::W, unsafe { sse2::chunk(&chunk, both) }.map(Vec::from)));
                }
                if left >= avx2::W && std::arch::is_x86_feature_detected!("avx2") {
                    // SAFETY: the processor has AVX2, checked above.
                    widths.push((avx2::W, unsafe { avx2::chunk(&chunk, both) }.map(Vec::from)));
                }
                for (width, got) in widths {
                    let got =
                        got.unwrap_or_else(|| panic!("{name}: no lane is at a critical angle"));
                    for (l, [s, p]) in got.iter().enumerate() {
                        let i = start + l;
                        assert_eq!(
                            bits(s),
                            bits(&point(&chunk, i, Polarization::S)),
                            "{name}, width {width}, s at {i}"
                        );
                        assert_eq!(
                            bits(p),
                            bits(&point(&chunk, i, Polarization::P)),
                            "{name}, width {width}, p at {i}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn a_grid_of_any_length_is_its_point_calls() {
        for (name, (wavelengths, angles, stack)) in cases() {
            for n in 1..=wavelengths.len() {
                let angles: Vec<f64> = if angles.len() > 1 {
                    angles[..n].to_vec()
                } else {
                    angles.clone()
                };
                let cut = GridStack {
                    incident: stack.incident[..n].to_vec(),
                    substrate: stack.substrate[..n].to_vec(),
                    layers: stack
                        .layers
                        .iter()
                        .map(|l| GridLayer {
                            index: l.index[..n].to_vec(),
                            thickness_nm: l.thickness_nm,
                        })
                        .collect(),
                };
                let got = spectrum(&wavelengths[..n], &angles, &cut).unwrap();
                let chunk = Chunk {
                    wavelengths_nm: &wavelengths[..n],
                    angles_deg: &angles,
                    stack: &cut,
                    start: 0,
                };
                for i in 0..n {
                    for (pol, side) in [(Polarization::S, &got.s), (Polarization::P, &got.p)] {
                        let want = point(&chunk, i, pol).rta;
                        assert_eq!(
                            side.reflectance[i].to_bits(),
                            want.reflectance.to_bits(),
                            "{name}, {n} wavelengths, R at {i}"
                        );
                        assert_eq!(
                            side.transmittance[i].to_bits(),
                            want.transmittance.to_bits(),
                            "{name}, {n} wavelengths, T at {i}"
                        );
                        assert_eq!(
                            side.absorptance[i].to_bits(),
                            want.absorptance.to_bits(),
                            "{name}, {n} wavelengths, A at {i}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn the_thick_case_reaches_the_held_back_and_rescaled_products() {
        let (wavelengths, angles, stack) = cases().swap_remove(4).1;
        let chunk = Chunk {
            wavelengths_nm: &wavelengths,
            angles_deg: &angles,
            stack: &stack,
            start: 0,
        };
        let c = point(&chunk, 0, Polarization::S);
        assert!(c.transmission_log_scale > 0.0, "a layer is held back");
        let mut product = Product::new();
        let a = Incidence::new(angles[0]);
        for layer in &stack.layers {
            let cos = snell_cos_theta(stack.incident[0], a, layer.index[0]);
            let (m, excess) = crate::layer::layer_matrix(
                layer.index[0],
                layer.thickness_nm,
                wavelengths[0],
                cos,
                Polarization::S,
            );
            product.m = product.m.mul(m);
            let rescale = crate::arith::rescale(&mut product.m);
            product.add_scales(excess, rescale);
        }
        assert!(product.rescaled > 0.0, "the product is rescaled");
    }
}
