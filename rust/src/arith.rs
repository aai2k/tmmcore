//! Complex arithmetic and 2x2 matrices the kernel is built from.
//!
//! Division and the elementary functions are written out rather than taken from
//! `num_complex`, so the kernel's rounding is the one tmmcore's `primitives.js`
//! has: the square root goes through the polar form, and division through the
//! squared modulus of the divisor.

use num_complex::Complex64;

/// Past this largest component a matrix product is divided by it (see [`rescale`]).
pub(crate) const RESCALE_THRESHOLD: f64 = 1e100;

pub(crate) const ZERO: Complex64 = Complex64::new(0.0, 0.0);
pub(crate) const ONE: Complex64 = Complex64::new(1.0, 0.0);

/// `a / b` as `(a conj(b)) / |b|^2`.
pub(crate) fn div(a: Complex64, b: Complex64) -> Complex64 {
    let d = b.re * b.re + b.im * b.im;
    Complex64::new(
        (a.re * b.re + a.im * b.im) / d,
        (a.im * b.re - a.re * b.im) / d,
    )
}

/// Principal square root through the polar form: `sqrt|a|` at half the argument.
pub(crate) fn sqrt(a: Complex64) -> Complex64 {
    let r = (a.re * a.re + a.im * a.im).sqrt().sqrt();
    let theta = a.im.atan2(a.re) / 2.0;
    Complex64::new(r * theta.cos(), r * theta.sin())
}

/// Use the same phase rounding for scalar and vector calculations. System
/// cosines can differ by one ulp and change which lossless sample wins a tie.
pub(crate) use libm::sincos as phase_sin_cos;

/// Complex cosine and sine of the layer phase, in matrix order.
pub(crate) fn cos_sin(a: Complex64) -> (Complex64, Complex64) {
    let (sin, cos) = phase_sin_cos(a.re);
    let (cosh, sinh) = (a.im.cosh(), a.im.sinh());
    (
        Complex64::new(cos * cosh, -sin * sinh),
        Complex64::new(sin * cosh, cos * sinh),
    )
}

/// `[[a, b], [c, d]]`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Mat2 {
    pub a: Complex64,
    pub b: Complex64,
    pub c: Complex64,
    pub d: Complex64,
}

impl Mat2 {
    pub const IDENTITY: Mat2 = Mat2 {
        a: ONE,
        b: ZERO,
        c: ZERO,
        d: ONE,
    };

    pub fn mul(self, o: Mat2) -> Mat2 {
        Mat2 {
            a: self.a * o.a + self.b * o.c,
            b: self.a * o.b + self.b * o.d,
            c: self.c * o.a + self.d * o.c,
            d: self.c * o.b + self.d * o.d,
        }
    }

    /// The matrix times the column vector `[x, y]`.
    pub fn apply(self, v: Vec2) -> Vec2 {
        Vec2 {
            x: self.a * v.x + self.b * v.y,
            y: self.c * v.x + self.d * v.y,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Vec2 {
    pub x: Complex64,
    pub y: Complex64,
}

/// Divides `m` by its largest real or imaginary component when that exceeds
/// 1e100, and returns the natural log of the divisor, 0 when nothing was done.
///
/// A common real factor cancels from the reflectance (Macleod, Thin-Film
/// Optical Filters 5th ed., Eq. 2.123); the caller keeps its log for the
/// transmittance (Eq. 2.125), so a product of many opaque layers cannot overflow.
pub(crate) fn rescale(m: &mut Mat2) -> f64 {
    let parts = [m.a, m.b, m.c, m.d];
    let mut scale = 0.0_f64;
    for z in parts {
        scale = scale.max(z.re.abs()).max(z.im.abs());
    }
    if scale <= RESCALE_THRESHOLD {
        return 0.0;
    }
    let inverse = 1.0 / scale;
    for z in [&mut m.a, &mut m.b, &mut m.c, &mut m.d] {
        z.re *= inverse;
        z.im *= inverse;
    }
    scale.ln()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transparent_layer_phase_has_the_same_rounding_on_each_platform() {
        // A 29.9 nm MgF2 film at 616 2/3 nm. The system cosines on Windows and
        // Linux differ by one unit in the last place at this phase.
        let phase = std::hint::black_box(0.419_575_086_791_612_54);
        let (cos, sin) = cos_sin(Complex64::new(phase, 0.0));
        assert_eq!(cos.re.to_bits(), 0x3fed_3971_7b9f_d98f);
        assert_eq!(sin.re.to_bits(), 0x3fda_1263_d2f1_cdb8);
    }

    #[test]
    fn rescale_leaves_small_matrices_alone() {
        let mut m = Mat2::IDENTITY;
        assert_eq!(rescale(&mut m), 0.0);
        assert_eq!(m.a, ONE);
    }

    #[test]
    fn rescale_divides_by_the_largest_component() {
        let mut m = Mat2::IDENTITY;
        m.b = Complex64::new(0.0, 4e100);
        let log = rescale(&mut m);
        assert_eq!(log, 4e100_f64.ln());
        assert_eq!(m.b, Complex64::new(0.0, 1.0));
    }

    #[test]
    fn division_matches_the_textbook_quotient() {
        let q = div(Complex64::new(1.0, 2.0), Complex64::new(3.0, -4.0));
        // (1 + 2i)(3 + 4i) / 25 = (-5 + 10i) / 25
        assert_eq!(q, Complex64::new(-0.2, 0.4));
    }

    #[test]
    fn square_root_takes_the_root_with_positive_imaginary_part_on_the_cut() {
        let root = sqrt(Complex64::new(-4.0, 0.0));
        assert!(root.re.abs() < 1e-15 && (root.im - 2.0).abs() < 1e-15);
    }
}
