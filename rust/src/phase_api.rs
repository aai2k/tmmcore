use crate::{
    Complex64, GridValues, Jet, JetLayer, JetStack, PhaseDispersion, PhaseJacobian, Polarization,
    SpectralStack, Stack, TmmError, phase_dispersion, phase_thickness_jacobian,
};

/// Choose a fixed angle in degrees, or give the sine of the angle as a
/// Taylor jet in angular frequency when the incident angle disperses.
#[derive(Clone, Copy, Debug)]
pub enum PhaseIncidence<A = f64, J = Jet> {
    Angle(A),
    Sine(J),
}

/// Phase options. At normal incidence the polarization may be omitted,
/// in which case s is used. At oblique incidence give s or p explicitly.
#[derive(Clone, Copy, Debug)]
pub struct PhaseOptions<A = f64, J = Jet> {
    pub incidence: PhaseIncidence<A, J>,
    pub polarization: Option<Polarization>,
}

impl<A: Default, J> Default for PhaseOptions<A, J> {
    fn default() -> Self {
        Self {
            incidence: PhaseIncidence::Angle(A::default()),
            polarization: None,
        }
    }
}

/// Options for a phase grid. Angles and sine jets can each be given as one
/// value for the whole grid or one value per wavelength.
pub type PhaseGridOptions<'a> = PhaseOptions<GridValues<'a, f64>, GridValues<'a, Jet>>;

/// Phase, GD, GDD, TOD and squared magnitude of r and t at one wavelength.
/// Indices are jets in angular frequency. Use `Jet::constant` for a medium
/// with no dispersion.
pub fn phase(
    stack: &Stack<'_, Jet>,
    wavelength_nm: f64,
    options: PhaseOptions,
) -> Result<PhaseDispersion, TmmError> {
    phase_at(stack, wavelength_nm, options, phase_dispersion)
}

/// Phase and its exact derivatives in each layer's thickness.
pub fn phase_jacobian(
    stack: &Stack<'_, Jet>,
    wavelength_nm: f64,
    options: PhaseOptions,
) -> Result<PhaseJacobian, TmmError> {
    phase_at(stack, wavelength_nm, options, phase_thickness_jacobian)
}

/// Phase in wavelength order. At each wavelength, an undefined r or t phase
/// is represented by `None` on that side.
pub fn phase_spectrum(
    stack: &SpectralStack<'_, Jet>,
    wavelengths_nm: &[f64],
    options: PhaseGridOptions<'_>,
) -> Result<Vec<PhaseDispersion>, TmmError> {
    phase_grid(stack, wavelengths_nm, options, phase_dispersion)
}

/// Phase and its thickness Jacobian in wavelength order. Each result keeps
/// its own r and t phase, with derivatives in layer order on each defined side.
pub fn phase_jacobian_spectrum(
    stack: &SpectralStack<'_, Jet>,
    wavelengths_nm: &[f64],
    options: PhaseGridOptions<'_>,
) -> Result<Vec<PhaseJacobian>, TmmError> {
    phase_grid(stack, wavelengths_nm, options, phase_thickness_jacobian)
}

fn zero_jet(jet: &Jet) -> bool {
    jet.0.iter().all(|value| *value == Complex64::new(0.0, 0.0))
}

fn polarization_for(
    polarization: Option<Polarization>,
    normal: bool,
) -> Result<Polarization, TmmError> {
    match polarization {
        Some(pol) => Ok(pol),
        None if normal => Ok(Polarization::S),
        None => Err(TmmError::PhasePolarizationRequired),
    }
}

fn angle_and_sine(incidence: PhaseIncidence) -> (f64, Option<Jet>) {
    match incidence {
        PhaseIncidence::Angle(angle) => (angle, None),
        PhaseIncidence::Sine(sine) => (0.0, Some(sine)),
    }
}

type PhaseKernel<T> = fn(f64, f64, Polarization, Option<f64>, &JetStack) -> Result<T, TmmError>;

fn phase_at<T>(
    stack: &Stack<'_, Jet>,
    wavelength_nm: f64,
    options: PhaseOptions,
    run: PhaseKernel<T>,
) -> Result<T, TmmError> {
    let (angle, incident_sine) = angle_and_sine(options.incidence);
    let normal = angle == 0.0 && incident_sine.as_ref().is_none_or(zero_jet);
    let pol = polarization_for(options.polarization, normal)?;
    let point = JetStack {
        incident: stack.incident,
        substrate: stack.substrate,
        layers: stack.layers.to_vec(),
        incident_sine,
    };
    run(wavelength_nm, angle, pol, None, &point)
}

fn phase_grid<T>(
    stack: &SpectralStack<'_, Jet>,
    wavelengths_nm: &[f64],
    options: PhaseGridOptions<'_>,
    run: PhaseKernel<T>,
) -> Result<Vec<T>, TmmError> {
    let count = wavelengths_nm.len();
    let normal = match options.incidence {
        PhaseIncidence::Angle(angles) => {
            angles.check_length("angles", count)?;
            angles.all(|angle| *angle == 0.0)
        }
        PhaseIncidence::Sine(sines) => {
            sines.check_length("incident sine jets", count)?;
            sines.all(zero_jet)
        }
    };
    let pol = polarization_for(options.polarization, normal)?;
    stack
        .incident
        .check_length("incident medium index", count)?;
    stack.substrate.check_length("substrate index", count)?;
    for layer in stack.layers {
        layer.index.check_length("layer index", count)?;
    }

    let mut point = JetStack {
        incident: Jet::constant(Complex64::new(0.0, 0.0)),
        substrate: Jet::constant(Complex64::new(0.0, 0.0)),
        layers: Vec::with_capacity(stack.layers.len()),
        incident_sine: None,
    };
    wavelengths_nm
        .iter()
        .enumerate()
        .map(|(i, &wavelength_nm)| {
            let incidence = match options.incidence {
                PhaseIncidence::Angle(angles) => PhaseIncidence::Angle(angles.at(i)),
                PhaseIncidence::Sine(sines) => PhaseIncidence::Sine(sines.at(i)),
            };
            let (angle, incident_sine) = angle_and_sine(incidence);
            point.incident = stack.incident.at(i);
            point.substrate = stack.substrate.at(i);
            point.incident_sine = incident_sine;
            point.layers.clear();
            point
                .layers
                .extend(stack.layers.iter().map(|layer| JetLayer {
                    index: layer.index.at(i),
                    thickness_nm: layer.thickness_nm,
                }));
            run(wavelength_nm, angle, pol, None, &point)
        })
        .collect()
}
