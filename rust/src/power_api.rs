use crate::grid::PowerGrid;
use crate::{
    Complex64, GridValues, Hessian, HessianSpectrum, Jacobian, JacobianSpectrum, NeedleScan,
    Polarization, PolarizedSpectrum, Rta, RtaDerivative, SpectralStack, Spectrum, Stack, TmmError,
    coefficients, derivatives, mixed, spectrum, thickness_hessian, thickness_jacobian,
};

/// Selects the linear polarization or the equal-power average of s and p.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PowerPolarization {
    S,
    P,
    #[default]
    Average,
}

impl PowerPolarization {
    fn evaluate<T>(
        self,
        run: impl Fn(Polarization) -> Result<T, TmmError>,
        average: impl FnOnce(T, T) -> T,
    ) -> Result<T, TmmError> {
        match self {
            Self::S => run(Polarization::S),
            Self::P => run(Polarization::P),
            Self::Average => Ok(average(run(Polarization::S)?, run(Polarization::P)?)),
        }
    }
}

/// Options for powers and their thickness derivatives. The default is normal
/// incidence and the mean of s and p. Grid calls use `GridValues<f64>` for `A`.
#[derive(Clone, Copy, Debug, Default)]
pub struct RtaOptions<A = f64> {
    /// Angle from the normal in degrees.
    pub angle_deg: A,
    pub polarization: PowerPolarization,
}

/// Options for a needle scan. Candidates are in the order they are returned,
/// and fractions measure distance through a layer from its incident side.
#[derive(Clone, Copy, Debug)]
pub struct NeedleOptions<'a, I = Complex64, A = f64> {
    pub optics: RtaOptions<A>,
    pub candidates: &'a [I],
    pub fractions: &'a [f64],
}

impl<'a, I, A: Default> NeedleOptions<'a, I, A> {
    /// Scan the interfaces with the given candidates and default optical options.
    pub fn new(candidates: &'a [I]) -> Self {
        Self {
            optics: RtaOptions::default(),
            candidates,
            fractions: &[],
        }
    }
}

/// R, T and A at one wavelength in nm.
pub fn rta(stack: &Stack<'_>, wavelength_nm: f64, options: RtaOptions) -> Result<Rta, TmmError> {
    options.polarization.evaluate(
        |pol| Ok(coefficients(wavelength_nm, options.angle_deg, pol, stack)?.rta),
        average_rta,
    )
}

/// R, T and A when reflections across one or more thick layers add in power.
///
/// Pass one flag per layer in incident-to-substrate order, including absent
/// layers. `true` discards phase across that layer but retains its absorption.
/// A lossless incoherent layer at or above its critical angle carries no power
/// across the gap. To model evanescent coupling through a thin gap use `false`.
/// The s and p powers are combined only after all internal reflections.
///
/// An all-false mask gives [`rta`].
pub fn rta_mixed(
    stack: &Stack<'_>,
    incoherent: &[bool],
    wavelength_nm: f64,
    options: RtaOptions,
) -> Result<Rta, TmmError> {
    if !mixed::has_slabs(stack, incoherent)? {
        return rta(stack, wavelength_nm, options);
    }
    crate::stack::check_point(wavelength_nm, options.angle_deg, stack)?;
    options.polarization.evaluate(
        |pol| {
            Ok(mixed::solve(
                stack,
                incoherent,
                wavelength_nm,
                options.angle_deg,
                pol,
            ))
        },
        average_rta,
    )
}

/// The requested power channels and the separate s and p channels.
#[derive(Clone, Debug, PartialEq)]
pub struct RtaSpectrum {
    pub rta: PolarizedSpectrum,
    pub s: PolarizedSpectrum,
    pub p: PolarizedSpectrum,
}

/// R, T and A at each wavelength in nm. Each index and the angle may be
/// constant or sampled once per wavelength. For only one polarization use
/// [`rta_spectrum_polarized`].
pub fn rta_spectrum(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    options: RtaOptions<GridValues<'_, f64>>,
) -> Result<RtaSpectrum, TmmError> {
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), options.angle_deg)?;
    let result = spectrum(wavelengths_nm, grid.angles(), &grid.stack)?;
    Ok(select_spectrum(result, options.polarization))
}

/// R, T and A of a coherent stack for one linear polarization only.
/// Angles are in degrees from the normal, constant or sampled per wavelength.
/// The result matches the corresponding s or p channel of [`rta_spectrum`].
pub fn rta_spectrum_polarized(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    angle_deg: GridValues<'_, f64>,
    polarization: Polarization,
) -> Result<PolarizedSpectrum, TmmError> {
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), angle_deg)?;
    let band = spectrum::Band::new(wavelengths_nm, grid.angles(), &grid.stack)?;
    let [side] = band.channels([polarization]);
    Ok(side)
}

/// [`rta_mixed`] on a wavelength grid in nm, with one flag per layer for
/// the whole grid. Indices and angles may be constant or sampled. Returns
/// the requested powers and the separate s and p spectra as in [`rta_spectrum`].
///
/// # Example
#[doc = concat!("\n```rust\n", include_str!("../examples/coated_plate.rs"), "```")]
pub fn rta_spectrum_mixed(
    stack: &SpectralStack<'_>,
    incoherent: &[bool],
    wavelengths_nm: &[f64],
    options: RtaOptions<GridValues<'_, f64>>,
) -> Result<RtaSpectrum, TmmError> {
    if !mixed::has_slabs(stack, incoherent)? {
        return rta_spectrum(stack, wavelengths_nm, options);
    }
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), options.angle_deg)?;
    let band = spectrum::Band::new(wavelengths_nm, grid.angles(), &grid.stack)?;
    let result = mixed::spectrum(&band, incoherent);
    Ok(select_spectrum(result, options.polarization))
}

pub(crate) fn select_spectrum(result: Spectrum, polarization: PowerPolarization) -> RtaSpectrum {
    let rta = match polarization {
        PowerPolarization::S => result.s.clone(),
        PowerPolarization::P => result.p.clone(),
        PowerPolarization::Average => result.average(),
    };
    RtaSpectrum {
        rta,
        s: result.s,
        p: result.p,
    }
}

/// R, T and A and their exact derivatives per nm of layer thickness.
pub fn jacobian(
    stack: &Stack<'_>,
    wavelength_nm: f64,
    options: RtaOptions,
) -> Result<Jacobian, TmmError> {
    options.polarization.evaluate(
        |pol| thickness_jacobian(wavelength_nm, options.angle_deg, pol, stack),
        average_jacobian,
    )
}

/// The thickness Jacobian at each wavelength, in wavelength-major order.
pub fn jacobian_spectrum(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    options: RtaOptions<GridValues<'_, f64>>,
) -> Result<JacobianSpectrum, TmmError> {
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), options.angle_deg)?;
    options.polarization.evaluate(
        |pol| derivatives::jacobian_spectrum(wavelengths_nm, grid.angles(), &grid.stack, pol),
        average_jacobian_spectrum,
    )
}

/// The Jacobian and second derivatives per nm squared of layer thickness.
pub fn hessian(
    stack: &Stack<'_>,
    wavelength_nm: f64,
    options: RtaOptions,
) -> Result<Hessian, TmmError> {
    options.polarization.evaluate(
        |pol| thickness_hessian(wavelength_nm, options.angle_deg, pol, stack),
        |mut s, p| {
            s.jacobian = average_jacobian(s.jacobian, p.jacobian);
            average_slice(&mut s.d2_reflectance, &p.d2_reflectance);
            average_slice(&mut s.d2_transmittance, &p.d2_transmittance);
            average_slice(&mut s.d2_absorptance, &p.d2_absorptance);
            s
        },
    )
}

/// The thickness Hessian at each wavelength, in wavelength-major order.
pub fn hessian_spectrum(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    options: RtaOptions<GridValues<'_, f64>>,
) -> Result<HessianSpectrum, TmmError> {
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), options.angle_deg)?;
    options.polarization.evaluate(
        |pol| derivatives::hessian_spectrum(wavelengths_nm, grid.angles(), &grid.stack, pol),
        |mut s, p| {
            s.jacobian = average_jacobian_spectrum(s.jacobian, p.jacobian);
            average_slice(&mut s.d2_reflectance, &p.d2_reflectance);
            average_slice(&mut s.d2_transmittance, &p.d2_transmittance);
            average_slice(&mut s.d2_absorptance, &p.d2_absorptance);
            s
        },
    )
}

/// The initial rate of change of R, T and A as a candidate layer grows at each
/// interface and at the requested fractions inside each layer.
pub fn needle_scan(
    stack: &Stack<'_>,
    wavelength_nm: f64,
    options: NeedleOptions<'_>,
) -> Result<NeedleScan, TmmError> {
    options.optics.polarization.evaluate(
        |pol| {
            derivatives::needle_scan(
                wavelength_nm,
                options.optics.angle_deg,
                pol,
                stack,
                options.candidates,
                options.fractions,
            )
        },
        average_needle_scan,
    )
}

/// One needle scan per wavelength, in input order. Each candidate's index may
/// be constant or sampled once per wavelength.
pub fn needle_scan_spectrum(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    options: NeedleOptions<'_, GridValues<'_, Complex64>, GridValues<'_, f64>>,
) -> Result<Vec<NeedleScan>, TmmError> {
    let count = wavelengths_nm.len();
    let grid = PowerGrid::new(stack, count, options.optics.angle_deg)?;
    let candidates = options
        .candidates
        .iter()
        .map(|candidate| candidate.expand("candidate index", count))
        .collect::<Result<Vec<_>, _>>()?;
    options.optics.polarization.evaluate(
        |pol| {
            derivatives::needle_scan_spectrum(
                wavelengths_nm,
                grid.angles(),
                &grid.stack,
                pol,
                &candidates,
                options.fractions,
            )
        },
        |s, p| {
            s.into_iter()
                .zip(p)
                .map(|(s, p)| average_needle_scan(s, p))
                .collect()
        },
    )
}

fn average_slice(s: &mut [f64], p: &[f64]) {
    for (s, p) in s.iter_mut().zip(p) {
        *s = (*s + p) / 2.0;
    }
}

fn average_rta(s: Rta, p: Rta) -> Rta {
    Rta {
        reflectance: (s.reflectance + p.reflectance) / 2.0,
        transmittance: (s.transmittance + p.transmittance) / 2.0,
        absorptance: (s.absorptance + p.absorptance) / 2.0,
    }
}

fn average_jacobian(mut s: Jacobian, p: Jacobian) -> Jacobian {
    s.rta = average_rta(s.rta, p.rta);
    average_slice(&mut s.d_reflectance, &p.d_reflectance);
    average_slice(&mut s.d_transmittance, &p.d_transmittance);
    average_slice(&mut s.d_absorptance, &p.d_absorptance);
    s
}

fn average_jacobian_spectrum(mut s: JacobianSpectrum, p: JacobianSpectrum) -> JacobianSpectrum {
    average_slice(&mut s.rta.reflectance, &p.rta.reflectance);
    average_slice(&mut s.rta.transmittance, &p.rta.transmittance);
    average_slice(&mut s.rta.absorptance, &p.rta.absorptance);
    average_slice(&mut s.d_reflectance, &p.d_reflectance);
    average_slice(&mut s.d_transmittance, &p.d_transmittance);
    average_slice(&mut s.d_absorptance, &p.d_absorptance);
    s
}

fn average_needles(s: &mut [RtaDerivative], p: &[RtaDerivative]) {
    for (s, p) in s.iter_mut().zip(p) {
        s.d_reflectance = (s.d_reflectance + p.d_reflectance) / 2.0;
        s.d_transmittance = (s.d_transmittance + p.d_transmittance) / 2.0;
        s.d_absorptance = (s.d_absorptance + p.d_absorptance) / 2.0;
    }
}

fn average_needle_scan(mut s: NeedleScan, p: NeedleScan) -> NeedleScan {
    s.rta = average_rta(s.rta, p.rta);
    for (s, p) in s.gaps.iter_mut().zip(p.gaps) {
        average_needles(s, &p);
    }
    for (s, p) in s.intra.iter_mut().zip(p.intra) {
        for (s, p) in s.iter_mut().zip(p) {
            average_needles(s, &p);
        }
    }
    s
}
