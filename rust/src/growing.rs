//! Incremental coating growth as in `src/c/growing.c`. The finished coating
//! is built once. A new layer lies on the incident side, so its matrix
//! multiplies the finished product from the left.
//!
//! See Tikhonravov and Trubetskov, Appl. Opt. 44, 6877-6884 (2005),
//! doi:10.1364/AO.44.006877.

use crate::arith::{self, Vec2};
use crate::grid::PowerGrid;
use crate::layer::{
    Incidence, admittance, incident_cos_theta, layer_matrix, snell_cos_theta, substrate_vector,
};
use crate::spectrum::validate_grid;
use crate::stack::{Product, check_index, check_point, finish};
use crate::{Complex64, GridValues, Location, Polarization, SpectralStack, Stack, TmmError};

/// Powers at the coated surface for one polarization, as fractions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfacePowers {
    /// Reflectance from the incident side.
    pub reflectance: f64,
    /// Transmittance into the substrate.
    pub transmittance: f64,
    /// Reflectance from the substrate side, at the same transverse invariant.
    pub reverse_reflectance: f64,
}

/// Forward R and T and reverse R for both polarizations, at one wavelength
/// and one thickness. These are the coated-surface passes for a witness plate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MonitorSample {
    pub s: SurfacePowers,
    pub p: SurfacePowers,
}

/// Options for sampling a growing layer at one wavelength.
#[derive(Clone, Copy, Debug)]
pub struct MonitorOptions<'a> {
    pub angle_deg: f64,
    /// Complex refractive index of the growing layer.
    pub top: Complex64,
    pub thicknesses_nm: &'a [f64],
}

/// Sample a layer growing on the finished `stack` at one wavelength in nm.
/// Results follow the thickness input. A nonpositive or NaN thickness samples
/// the finished stack by itself.
pub fn monitor_curve(
    stack: &Stack<'_>,
    wavelength_nm: f64,
    options: MonitorOptions<'_>,
) -> Result<Vec<MonitorSample>, TmmError> {
    check_point(wavelength_nm, options.angle_deg, stack)?;
    check_index(options.top, Location::Top)?;
    let mut point = MonitorPoint::new(
        wavelength_nm,
        options.angle_deg,
        stack.incident,
        stack.substrate,
    );
    for layer in stack.layers {
        point.fold(layer.index, layer.thickness_nm, false);
    }
    let material = point.material(options.top);
    options
        .thicknesses_nm
        .iter()
        .map(|&thickness| {
            check_growing_thickness(thickness)?;
            Ok(point.sample(Some(material), thickness))
        })
        .collect()
}

/// Sample the coated surface after each layer is deposited on the wavelength
/// grid. The stack is given incident side first, and the results proceed from
/// the substrate outward. The outer vector is indexed by deposition step,
/// and the inner by wavelength. An absent layer repeats the previous result.
pub fn deposition_spectra(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    angle_deg: GridValues<'_, f64>,
) -> Result<Vec<Vec<MonitorSample>>, TmmError> {
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), angle_deg)?;
    let mut points = grid_points(wavelengths_nm, &grid)?;
    Ok(grid
        .stack
        .layers
        .iter()
        .rev()
        .map(|layer| {
            points
                .iter_mut()
                .zip(&layer.index)
                .map(|(point, &index)| {
                    point.fold(index, layer.thickness_nm, true);
                    point.powers()
                })
                .collect()
        })
        .collect())
}

/// The finished coating over a wavelength grid, ready to sample repeatedly
/// with a growing layer on top. Drop the value to release its storage.
pub struct GrowingStack {
    points: Vec<MonitorPoint>,
    top: Option<Vec<Material>>,
}

/// Build the finished coating once, with layers in incident-to-substrate order.
pub fn growing_stack(
    stack: &SpectralStack<'_>,
    wavelengths_nm: &[f64],
    angle_deg: GridValues<'_, f64>,
) -> Result<GrowingStack, TmmError> {
    let grid = PowerGrid::new(stack, wavelengths_nm.len(), angle_deg)?;
    let mut points = grid_points(wavelengths_nm, &grid)?;
    for layer in &grid.stack.layers {
        for (point, &index) in points.iter_mut().zip(&layer.index) {
            point.fold(index, layer.thickness_nm, false);
        }
    }
    Ok(GrowingStack { points, top: None })
}

impl GrowingStack {
    /// Set or replace the growing layer's index. Each sample reuses the
    /// finished coating, including after a change of top material.
    pub fn set_top(&mut self, top: GridValues<'_, Complex64>) -> Result<(), TmmError> {
        top.check_length("top layer index", self.points.len())?;
        let materials = self
            .points
            .iter()
            .enumerate()
            .map(|(i, point)| {
                let index = top.at(i);
                check_index(index, Location::Top)?;
                Ok(point.material(index))
            })
            .collect::<Result<_, TmmError>>()?;
        self.top = Some(materials);
        Ok(())
    }

    /// Sample the grid at a growing-layer thickness in nm. A nonpositive or
    /// NaN thickness gives the finished coating and does not require a top.
    pub fn sample(&self, thickness_nm: f64) -> Result<Vec<MonitorSample>, TmmError> {
        let mut out = Vec::new();
        self.sample_into(thickness_nm, &mut out)?;
        Ok(out)
    }

    /// Replace the output with a new sample, reusing its allocation.
    /// On an input error the output is left as it was.
    pub fn sample_into(
        &self,
        thickness_nm: f64,
        out: &mut Vec<MonitorSample>,
    ) -> Result<(), TmmError> {
        check_growing_thickness(thickness_nm)?;
        let top = if thickness_nm > 0.0 {
            Some(self.top.as_deref().ok_or(TmmError::MissingGrowingLayer)?)
        } else {
            None
        };
        out.clear();
        out.extend(
            self.points
                .iter()
                .enumerate()
                .map(|(i, point)| point.sample(top.map(|top| top[i]), thickness_nm)),
        );
        Ok(())
    }
}

fn check_growing_thickness(thickness_nm: f64) -> Result<(), TmmError> {
    if thickness_nm == f64::INFINITY {
        Err(TmmError::InvalidGrowingThickness)
    } else {
        Ok(())
    }
}

fn grid_points(
    wavelengths_nm: &[f64],
    grid: &PowerGrid<'_>,
) -> Result<Vec<MonitorPoint>, TmmError> {
    validate_grid(wavelengths_nm, grid.angles(), &grid.stack)?;
    Ok(wavelengths_nm
        .iter()
        .enumerate()
        .map(|(i, &wavelength_nm)| {
            MonitorPoint::new(
                wavelength_nm,
                grid.angle.at(i),
                grid.stack.incident[i],
                grid.stack.substrate[i],
            )
        })
        .collect())
}

#[derive(Clone, Copy)]
struct Material {
    index: Complex64,
    cosine: Complex64,
}

#[derive(Clone, Copy)]
struct Channel {
    polarization: Polarization,
    incident_admittance: Complex64,
    substrate: Vec2,
    product: Product,
}

impl Channel {
    fn fold(&mut self, wavelength_nm: f64, material: Material, thickness_nm: f64, on_top: bool) {
        let (matrix, excess) = layer_matrix(
            material.index,
            thickness_nm,
            wavelength_nm,
            material.cosine,
            self.polarization,
        );
        let product = &mut self.product;
        product.m = if on_top {
            matrix.mul(product.m)
        } else {
            product.m.mul(matrix)
        };
        let rescale = arith::rescale(&mut product.m);
        product.add_scales(excess, rescale);
    }

    fn powers(self) -> SurfacePowers {
        let eta0 = self.incident_admittance;
        let forward = finish(&self.product, eta0, self.substrate).rta;
        let m = self.product.m;
        // Every layer matrix is invariant when reflected across its
        // anti-diagonal. This reflection reverses the order of the product.
        let b = m.d + m.b * eta0;
        let c = m.c + m.a * eta0;
        let eta_s_b = self.substrate.y * b;
        let b_s_c = self.substrate.x * c;
        let reverse = arith::div(eta_s_b - b_s_c, eta_s_b + b_s_c);
        SurfacePowers {
            reflectance: forward.reflectance,
            transmittance: forward.transmittance,
            reverse_reflectance: reverse.norm_sqr(),
        }
    }
}

struct MonitorPoint {
    wavelength_nm: f64,
    incident: Complex64,
    incidence: Incidence,
    channels: [Channel; 2],
}

impl MonitorPoint {
    fn new(wavelength_nm: f64, angle_deg: f64, incident: Complex64, substrate: Complex64) -> Self {
        let incidence = Incidence::new(angle_deg);
        let cosine0 = incident_cos_theta(incident, incidence);
        let cosine_s = snell_cos_theta(incident, incidence, substrate);
        let channels = [Polarization::S, Polarization::P].map(|polarization| Channel {
            polarization,
            incident_admittance: admittance(incident, cosine0, polarization),
            substrate: substrate_vector(substrate, cosine_s, polarization),
            product: Product::new(),
        });
        Self {
            wavelength_nm,
            incident,
            incidence,
            channels,
        }
    }

    fn material(&self, index: Complex64) -> Material {
        Material {
            index,
            cosine: snell_cos_theta(self.incident, self.incidence, index),
        }
    }

    fn fold(&mut self, index: Complex64, thickness_nm: f64, on_top: bool) {
        if thickness_nm > 0.0 {
            let material = self.material(index);
            for channel in &mut self.channels {
                channel.fold(self.wavelength_nm, material, thickness_nm, on_top);
            }
        }
    }

    fn powers(&self) -> MonitorSample {
        let [s, p] = self.channels.map(Channel::powers);
        MonitorSample { s, p }
    }

    fn sample(&self, material: Option<Material>, thickness_nm: f64) -> MonitorSample {
        if let Some(material) = material.filter(|_| thickness_nm > 0.0) {
            let [s, p] = self.channels.map(|mut channel| {
                channel.fold(self.wavelength_nm, material, thickness_nm, true);
                channel.powers()
            });
            MonitorSample { s, p }
        } else {
            self.powers()
        }
    }
}
