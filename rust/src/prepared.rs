use crate::grid::PowerGrid;
use crate::power_api::select_spectrum;
use crate::spectrum::{Band, check_length, validate_grid};
use crate::stack::check_thickness;
use crate::{
    GridStack, GridValues, PowerPolarization, RtaOptions, RtaSpectrum, SpectralStack, TmmError,
    mixed,
};

/// An owned wavelength grid, angles, sampled indices and polarization selection.
/// Share it between threads or reuse it with different layer thicknesses.
/// Each [`evaluate`](Self::evaluate) call returns independent output arrays.
#[derive(Debug)]
pub struct PreparedRtaSpectrum {
    stack: GridStack,
    wavelengths_nm: Vec<f64>,
    angles_deg: Vec<f64>,
    polarization: PowerPolarization,
    incoherent: Vec<bool>,
}

/// Prepare the inputs to [`rta_spectrum`](crate::rta_spectrum) once for many
/// thickness sets. The wavelengths, angles and indices are checked and copied
/// here. Each evaluation takes a full set of replacement thicknesses in nm.
///
/// # Example
///
/// ```
/// use tmmcore::{Complex64, GridValues::Constant, Layer, Stack, prepare_rta_spectrum};
///
/// let stack = Stack {
///     incident: Constant(Complex64::new(1.0, 0.0)),
///     substrate: Constant(Complex64::new(1.52, 0.0)),
///     layers: &[Layer { index: Constant(Complex64::new(1.38, 0.0)), thickness_nm: 100.0 }],
/// };
/// let band = prepare_rta_spectrum(&stack, &[450.0, 550.0, 650.0], Default::default())?;
/// for d in [90.0, 100.0, 110.0] {
///     let spectrum = band.evaluate(&[d])?;
///     println!("{d} nm, R = {:?}", spectrum.rta.reflectance);
/// }
/// # Ok::<(), tmmcore::TmmError>(())
/// ```
pub fn prepare_rta_spectrum(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    options: RtaOptions<GridValues<'_, f64>>,
) -> Result<PreparedRtaSpectrum, TmmError> {
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), options.angle_deg)?;
    validate_grid(wavelengths_nm, grid.angles(), &grid.stack)?;
    Ok(PreparedRtaSpectrum {
        angles_deg: grid.angles().to_vec(),
        stack: grid.stack,
        wavelengths_nm: wavelengths_nm.to_vec(),
        polarization: options.polarization,
        incoherent: Vec::new(),
    })
}

/// Prepare the inputs to [`rta_spectrum_mixed`](crate::rta_spectrum_mixed).
/// The mask has one entry per layer, including layers initially at zero
/// thickness. Each flag applies whenever its layer has positive thickness.
pub fn prepare_rta_spectrum_mixed(
    stack: &SpectralStack<'_>,
    incoherent: &[bool],
    wavelengths_nm: &[f64],
    options: RtaOptions<GridValues<'_, f64>>,
) -> Result<PreparedRtaSpectrum, TmmError> {
    check_length("incoherent mask", stack.layers.len(), incoherent.len())?;
    let mut prepared = prepare_rta_spectrum(stack, wavelengths_nm, options)?;
    prepared.incoherent = incoherent.to_vec();
    Ok(prepared)
}

impl PreparedRtaSpectrum {
    /// Compute R, T and A for the selected polarization and for both s and p.
    /// Supply one physical thickness in nm per layer, starting at the incident
    /// side. The same thickness rules apply as for [`crate::Layer`].
    pub fn evaluate(&self, thicknesses_nm: &[f64]) -> Result<RtaSpectrum, TmmError> {
        check_length("thicknesses", self.stack.layers.len(), thicknesses_nm.len())?;
        for (i, &d) in thicknesses_nm.iter().enumerate() {
            check_thickness(d, i)?;
        }

        let band = Band {
            wavelengths_nm: &self.wavelengths_nm,
            angles_deg: &self.angles_deg,
            stack: &self.stack,
            thicknesses_nm: Some(thicknesses_nm),
        };
        let has_slabs = self
            .incoherent
            .iter()
            .zip(thicknesses_nm)
            .any(|(&flag, &d)| flag && d > 0.0);
        let result = if has_slabs {
            mixed::spectrum(&band, &self.incoherent)
        } else {
            band.spectrum()
        };
        Ok(select_spectrum(result, self.polarization))
    }
}
