use crate::derivatives::{DerivativeStack, grid_point, point_stack, reflection_jacobian};
use crate::grid::PowerGrid;
use crate::spectrum::Band;
use crate::stack::{check_point, solve};
use crate::{Complex64, GridValues, Polarization, SpectralStack, Stack, TmmError};

/// Sign of the ellipsometric phase difference. Psi is the same in both conventions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DeltaConvention {
    /// `arg(r_p) - arg(r_s) + 180°` in the kernel's `n + ik` convention.
    #[default]
    Reversed,
    /// The Azzam-Bashara convention, with the opposite Delta and thickness slope.
    Azzam,
}

/// Angle from the normal and phase convention. Defaults to normal incidence
/// and [`DeltaConvention::Reversed`]. Grid calls take `GridValues<f64>` for `A`.
#[derive(Clone, Copy, Debug, Default)]
pub struct EllipsometryOptions<A = f64> {
    pub angle_deg: A,
    pub delta_convention: DeltaConvention,
}

/// Reflection ellipsometry in degrees.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ellipsometry {
    /// In `[0, 90]`, or NaN if both reflection amplitudes vanish.
    pub psi_deg: f64,
    /// In `[0, 360)`, or NaN if either reflection amplitude vanishes.
    pub delta_deg: f64,
}

/// Reflection ellipsometry in degrees, in wavelength order.
#[derive(Clone, Debug, PartialEq)]
pub struct EllipsometrySpectrum {
    pub psi_deg: Vec<f64>,
    pub delta_deg: Vec<f64>,
}

/// Angles in degrees with one derivative per layer in degrees per nm.
#[derive(Clone, Debug, PartialEq)]
pub struct EllipsometryJacobian {
    pub psi_deg: f64,
    pub delta_deg: f64,
    pub n_layers: usize,
    pub d_psi_dd: Vec<f64>,
    pub d_delta_dd: Vec<f64>,
}

/// Angles in degrees with wavelength-major derivatives in degrees per nm.
/// The slope for wavelength `i` and layer `k` is at `i * n_layers + k`.
#[derive(Clone, Debug, PartialEq)]
pub struct EllipsometryJacobianSpectrum {
    pub psi_deg: Vec<f64>,
    pub delta_deg: Vec<f64>,
    pub n_layers: usize,
    pub d_psi_dd: Vec<f64>,
    pub d_delta_dd: Vec<f64>,
}

fn wrap(angle: f64) -> f64 {
    ((angle % 360.0) + 360.0) % 360.0
}

// At oblique incidence, rounding Snell's law and propagating through a
// uniform medium can leave a spurious reflection. Test material identity
// exactly so even very weak real reflections retain their phase.
fn homogeneous<I: Copy>(stack: &Stack<'_, I>, at: impl Fn(I) -> Complex64) -> bool {
    let incident = at(stack.incident);
    incident == at(stack.substrate)
        && stack
            .layers
            .iter()
            .filter(|l| l.thickness_nm > 0.0)
            .all(|l| at(l.index) == incident)
}

const UNDEFINED: Ellipsometry = Ellipsometry {
    psi_deg: f64::NAN,
    delta_deg: f64::NAN,
};

fn angles(rs: Complex64, rp: Complex64, convention: DeltaConvention) -> Ellipsometry {
    let (s, p) = (rs.norm(), rp.norm());
    let mut result = UNDEFINED;
    if !s.is_finite() || !p.is_finite() || (s == 0.0 && p == 0.0) {
        return result;
    }
    result.psi_deg = p.atan2(s).to_degrees();
    if s > 0.0 && p > 0.0 {
        let delta = wrap((rp.arg() - rs.arg()).to_degrees() + 180.0);
        result.delta_deg = match convention {
            DeltaConvention::Reversed => delta,
            DeltaConvention::Azzam => wrap(360.0 - delta),
        };
    }
    result
}

/// Psi and Delta of a coherent stack at one wavelength in nm.
///
/// `Psi = atan2(|r_p|, |r_s|)`. The p admittance here is `n / cos(theta)`, so
/// Delta includes a 180° shift relative to the difference of the arguments
/// of the kernel's reflection coefficients (Macleod, *Thin-Film Optical Filters*,
/// 5th ed., Eq. 14.17, p. 554 and Eq. 16.2, p. 609). At normal incidence a
/// reflecting stack gives Psi = 45° and Delta = 180°.
pub fn ellipsometry(
    stack: &Stack<'_>,
    wavelength_nm: f64,
    options: EllipsometryOptions,
) -> Result<Ellipsometry, TmmError> {
    check_point(wavelength_nm, options.angle_deg, stack)?;
    if homogeneous(stack, std::convert::identity) {
        return Ok(UNDEFINED);
    }
    let reflection = |pol| {
        let layers = stack.layers.iter().map(|l| (l.index, l.thickness_nm));
        solve(
            wavelength_nm,
            options.angle_deg,
            pol,
            stack.incident,
            stack.substrate,
            layers,
        )
        .reflection
    };
    Ok(angles(
        reflection(Polarization::S),
        reflection(Polarization::P),
        options.delta_convention,
    ))
}

/// [`ellipsometry`] at each wavelength, with constant or sampled indices and
/// angles. Delta is wrapped independently at each sample.
pub fn ellipsometry_spectrum(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    options: EllipsometryOptions<GridValues<'_, f64>>,
) -> Result<EllipsometrySpectrum, TmmError> {
    let n = wavelengths_nm.len();
    let grid = PowerGrid::new(stack, n, options.angle_deg)?;
    let band = Band::new(wavelengths_nm, grid.angles(), &grid.stack)?;
    let mut out = EllipsometrySpectrum {
        psi_deg: Vec::with_capacity(n),
        delta_deg: Vec::with_capacity(n),
    };
    band.each_row([Polarization::S, Polarization::P], |[s, p]| {
        let i = out.psi_deg.len();
        let point = if homogeneous(stack, |index| index.at(i)) {
            UNDEFINED
        } else {
            angles(s.reflection, p.reflection, options.delta_convention)
        };
        out.psi_deg.push(point.psi_deg);
        out.delta_deg.push(point.delta_deg);
    });
    Ok(out)
}

fn append_jacobian<I: Copy>(
    stack: &Stack<'_, I>,
    at: impl Fn(I) -> Complex64,
    products: impl Fn(Polarization) -> DerivativeStack,
    convention: DeltaConvention,
    (d_psi_dd, d_delta_dd): (&mut Vec<f64>, &mut Vec<f64>),
) -> Ellipsometry {
    let mut undefined_slopes = || {
        d_psi_dd.extend(std::iter::repeat_n(f64::NAN, stack.layers.len()));
        d_delta_dd.extend(std::iter::repeat_n(f64::NAN, stack.layers.len()));
    };
    if homogeneous(stack, at) {
        undefined_slopes();
        return UNDEFINED;
    }
    let (rs, ds) = reflection_jacobian(products(Polarization::S));
    let (rp, dp) = reflection_jacobian(products(Polarization::P));
    let point = angles(rs, rp, convention);
    if point.delta_deg.is_nan() {
        undefined_slopes();
        return point;
    }
    // Rotate dr into the frame of r. Its real part is d|r| and its
    // imaginary part is |r| d(arg r). Differentiate atan2 before wrapping.
    let (s, p) = (rs.norm(), rp.norm());
    let (us, up) = (rs.conj() / s, rp.conj() / p);
    let radius = s.hypot(p);
    for (drs, drp) in ds.zip(dp) {
        let (ds, dp) = (drs * us, drp * up);
        let d_psi = ((s / radius) * dp.re - (p / radius) * ds.re) / radius;
        let d_delta = dp.im / p - ds.im / s;
        d_psi_dd.push(d_psi.to_degrees());
        d_delta_dd.push(
            match convention {
                DeltaConvention::Reversed => d_delta,
                DeltaConvention::Azzam => -d_delta,
            }
            .to_degrees(),
        );
    }
    point
}

/// [`ellipsometry`] and analytic thickness slopes of Psi and unwrapped Delta
/// from the same scaled products as [`crate::thickness_jacobian`].
/// A zero thickness has its right-hand derivative. Negative or NaN thickness
/// has zero derivative. Both slopes are NaN if either reflection vanishes.
pub fn ellipsometry_jacobian(
    stack: &Stack<'_>,
    wavelength_nm: f64,
    options: EllipsometryOptions,
) -> Result<EllipsometryJacobian, TmmError> {
    check_point(wavelength_nm, options.angle_deg, stack)?;
    let n_layers = stack.layers.len();
    let mut d_psi_dd = Vec::with_capacity(n_layers);
    let mut d_delta_dd = Vec::with_capacity(n_layers);
    let angles = append_jacobian(
        stack,
        std::convert::identity,
        |pol| point_stack(wavelength_nm, options.angle_deg, pol, stack),
        options.delta_convention,
        (&mut d_psi_dd, &mut d_delta_dd),
    );
    Ok(EllipsometryJacobian {
        psi_deg: angles.psi_deg,
        delta_deg: angles.delta_deg,
        n_layers,
        d_psi_dd,
        d_delta_dd,
    })
}

/// [`ellipsometry_jacobian`] at each wavelength, with constant or sampled indices
/// and angles. Both derivative arrays keep the input layer order at every wavelength.
pub fn ellipsometry_jacobian_spectrum(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    options: EllipsometryOptions<GridValues<'_, f64>>,
) -> Result<EllipsometryJacobianSpectrum, TmmError> {
    let n = wavelengths_nm.len();
    let grid = PowerGrid::new(stack, n, options.angle_deg)?;
    let band = Band::new(wavelengths_nm, grid.angles(), &grid.stack)?;
    let n_layers = stack.layers.len();
    let mut out = EllipsometryJacobianSpectrum {
        psi_deg: Vec::with_capacity(n),
        delta_deg: Vec::with_capacity(n),
        n_layers,
        d_psi_dd: Vec::with_capacity(n * n_layers),
        d_delta_dd: Vec::with_capacity(n * n_layers),
    };
    for i in 0..n {
        let angles = append_jacobian(
            stack,
            |index| index.at(i),
            |pol| grid_point(wavelengths_nm, band.angles_deg, band.stack, pol, i),
            options.delta_convention,
            (&mut out.d_psi_dd, &mut out.d_delta_dd),
        );
        out.psi_deg.push(angles.psi_deg);
        out.delta_deg.push(angles.delta_deg);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arith::{ONE, ZERO};

    #[test]
    fn a_single_zero_preserves_psi_and_loses_the_relative_phase() {
        // Specify the amplitudes exactly. Rounding the Brewster angle can
        // leave a small but nonzero p reflection on some platforms.
        for (rs, rp, psi) in [(ONE, ZERO, 0.0), (ZERO, ONE, 90.0)] {
            let point = angles(rs, rp, DeltaConvention::Reversed);
            assert_eq!(point.psi_deg, psi);
            assert!(point.delta_deg.is_nan());
        }
    }
}
