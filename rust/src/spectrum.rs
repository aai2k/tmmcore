use crate::error::{Location, TmmError};
use crate::stack::{check_index, check_thickness, solve};
use crate::{Coefficients, Polarization, Rta};
use num_complex::Complex64;

/// A layer whose index is given at every wavelength of a grid.
#[derive(Clone, Debug, PartialEq)]
pub struct GridLayer {
    /// `n + ik` at each wavelength, in the order of the grid.
    pub index: Vec<Complex64>,
    /// Physical thickness in nm; see [`crate::Layer::thickness_nm`].
    pub thickness_nm: f64,
}

/// A stack over a wavelength grid: each medium's index per wavelength.
#[derive(Clone, Debug, PartialEq)]
pub struct GridStack {
    pub incident: Vec<Complex64>,
    pub substrate: Vec<Complex64>,
    /// From the incident side toward the substrate.
    pub layers: Vec<GridLayer>,
}

/// R, T and A at every wavelength of a grid, in the order of the grid.
#[derive(Clone, Debug, PartialEq)]
pub struct PolarizedSpectrum {
    pub reflectance: Vec<f64>,
    pub transmittance: Vec<f64>,
    pub absorptance: Vec<f64>,
}

impl PolarizedSpectrum {
    fn with_capacity(n: usize) -> Self {
        Self {
            reflectance: Vec::with_capacity(n),
            transmittance: Vec::with_capacity(n),
            absorptance: Vec::with_capacity(n),
        }
    }

    pub(crate) fn push(&mut self, rta: Rta) {
        self.reflectance.push(rta.reflectance);
        self.transmittance.push(rta.transmittance);
        self.absorptance.push(rta.absorptance);
    }
}

/// R, T and A in s and p over a wavelength grid.
#[derive(Clone, Debug, PartialEq)]
pub struct Spectrum {
    pub s: PolarizedSpectrum,
    pub p: PolarizedSpectrum,
}

impl Spectrum {
    pub(crate) fn with_capacity(n: usize) -> Self {
        Self {
            s: PolarizedSpectrum::with_capacity(n),
            p: PolarizedSpectrum::with_capacity(n),
        }
    }

    /// Unpolarized light: the mean of s and p, entry by entry.
    pub fn average(&self) -> PolarizedSpectrum {
        let mean = |s: &[f64], p: &[f64]| s.iter().zip(p).map(|(s, p)| (s + p) / 2.0).collect();
        PolarizedSpectrum {
            reflectance: mean(&self.s.reflectance, &self.p.reflectance),
            transmittance: mean(&self.s.transmittance, &self.p.transmittance),
            absorptance: mean(&self.s.absorptance, &self.p.absorptance),
        }
    }
}

pub(crate) fn check_length(
    what: &'static str,
    expected: usize,
    found: usize,
) -> Result<(), TmmError> {
    if expected == found {
        Ok(())
    } else {
        Err(TmmError::GridLength {
            what,
            expected,
            found,
        })
    }
}

/// R, T and A of `stack` in s and p at every wavelength of `wavelengths_nm`.
///
/// `angles_deg` holds one angle for the whole grid, or one per wavelength; the
/// angle is from the normal, in degrees. Every index list of `stack` has one entry
/// per wavelength. The same inputs one wavelength at a time through
/// [`crate::coefficients`] give the same numbers.
pub fn spectrum(
    wavelengths_nm: &[f64],
    angles_deg: &[f64],
    stack: &GridStack,
) -> Result<Spectrum, TmmError> {
    Ok(Band::new(wavelengths_nm, angles_deg, stack)?.spectrum())
}

/// One evaluation on a checked grid. Prepared spectra borrow the new
/// thicknesses without copying or changing the sampled indices.
pub(crate) struct Band<'a> {
    pub wavelengths_nm: &'a [f64],
    pub angles_deg: &'a [f64],
    pub stack: &'a GridStack,
    pub thicknesses_nm: Option<&'a [f64]>,
}

impl<'a> Band<'a> {
    pub fn new(
        wavelengths_nm: &'a [f64],
        angles_deg: &'a [f64],
        stack: &'a GridStack,
    ) -> Result<Self, TmmError> {
        validate_grid(wavelengths_nm, angles_deg, stack)?;
        Ok(Self {
            wavelengths_nm,
            angles_deg,
            stack,
            thicknesses_nm: None,
        })
    }

    pub fn angle(&self, i: usize) -> f64 {
        self.angles_deg[if self.angles_deg.len() == 1 { 0 } else { i }]
    }

    pub fn layers(&self) -> impl Iterator<Item = (&GridLayer, f64)> {
        self.stack.layers.iter().enumerate().map(|(i, layer)| {
            let d = self
                .thicknesses_nm
                .map_or(layer.thickness_nm, |values| values[i]);
            (layer, d)
        })
    }

    pub fn spectrum(&self) -> Spectrum {
        let [s, p] = self.channels([Polarization::S, Polarization::P]);
        Spectrum { s, p }
    }

    /// One or both linear polarizations, in request order.
    pub fn channels<const N: usize>(
        &self,
        polarizations: [Polarization; N],
    ) -> [PolarizedSpectrum; N] {
        let mut out =
            core::array::from_fn(|_| PolarizedSpectrum::with_capacity(self.wavelengths_nm.len()));
        self.each_row(polarizations, |row| {
            for (side, c) in out.iter_mut().zip(row) {
                side.push(c.rta);
            }
        });
        out
    }

    /// Visit the same scalar or SIMD coefficients for powers and ellipsometry.
    pub fn each_row<const N: usize>(
        &self,
        polarizations: [Polarization; N],
        mut visit: impl FnMut(&[Coefficients; N]),
    ) {
        let n = self.wavelengths_nm.len();
        let mut i = 0;
        while i < n {
            #[cfg(target_arch = "x86_64")]
            {
                let chunk = crate::lanes::Chunk {
                    band: self,
                    start: i,
                };
                if let Some(rows) = crate::lanes::solve(&chunk, polarizations) {
                    for row in &rows {
                        visit(row);
                    }
                    i += rows.len();
                    continue;
                }
            }
            let angle_deg = self.angle(i);
            let row = polarizations.map(|pol| {
                let layers = self.layers().map(|(l, d)| (l.index[i], d));
                solve(
                    self.wavelengths_nm[i],
                    angle_deg,
                    pol,
                    self.stack.incident[i],
                    self.stack.substrate[i],
                    layers,
                )
            });
            visit(&row);
            i += 1;
        }
    }
}

/// The checks every grid call makes: list lengths, finite wavelengths, angles and
/// indices, and no infinite thickness.
pub(crate) fn validate_grid(
    wavelengths_nm: &[f64],
    angles_deg: &[f64],
    stack: &GridStack,
) -> Result<(), TmmError> {
    let n = wavelengths_nm.len();
    if angles_deg.len() != 1 {
        check_length("angles", n, angles_deg.len())?;
    }
    check_length("incident medium index", n, stack.incident.len())?;
    check_length("substrate index", n, stack.substrate.len())?;
    for (i, layer) in stack.layers.iter().enumerate() {
        check_length("layer index", n, layer.index.len())?;
        check_thickness(layer.thickness_nm, i)?;
    }

    for i in 0..n {
        let wavelength_nm = wavelengths_nm[i];
        if !(wavelength_nm.is_finite() && wavelength_nm > 0.0) {
            return Err(TmmError::InvalidWavelength(wavelength_nm));
        }
        check_index(stack.incident[i], Location::Incident)?;
        check_index(stack.substrate[i], Location::Substrate)?;
        for (k, layer) in stack.layers.iter().enumerate() {
            check_index(layer.index[i], Location::Layer(k))?;
        }
    }
    for &angle in angles_deg {
        if !angle.is_finite() {
            return Err(TmmError::InvalidAngle(angle));
        }
    }
    Ok(())
}
