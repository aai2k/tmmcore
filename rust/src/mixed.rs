//! Incoherent reflection at parallel surfaces. Macleod, Thin-Film Optical
//! Filters, 5th ed., pp. 60-63, Eqs. 2.165 and 2.168-2.169. The power sum
//! uses separate forward and reverse transmittances as in Byrnes, Multilayer
//! optical calculations, arXiv:1603.02720, p. 12, Eqs. 25-30.

use crate::arith::{ONE, Vec2, ZERO};
use crate::grid::PowerGrid;
use crate::layer::{
    Incidence, admittance, incident_cos_theta, layer_absorptance, layer_matrix, snell_cos_theta,
    substrate_vector, transmitted_flux,
};
use crate::spectrum::{check_length, validate_grid};
use crate::stack::{finish, layer_product};
use crate::{Coefficients, Complex64, Layer, Polarization, Rta, Spectrum, Stack, TmmError};
use std::f64::consts::PI;

/// Below this difference from unity subtraction loses at least seven digits.
const CANCELLATION_LIMIT: f64 = 1e-7;

pub(crate) fn has_slabs<I>(stack: &Stack<'_, I>, incoherent: &[bool]) -> Result<bool, TmmError> {
    check_length("incoherent mask", stack.layers.len(), incoherent.len())?;
    Ok(stack
        .layers
        .iter()
        .zip(incoherent)
        .any(|(l, &flag)| flag && l.thickness_nm > 0.0))
}

pub(crate) fn spectrum(
    grid: &PowerGrid<'_>,
    incoherent: &[bool],
    wavelengths_nm: &[f64],
) -> Result<Spectrum, TmmError> {
    validate_grid(wavelengths_nm, grid.angles(), &grid.stack)?;
    let mut result = Spectrum::with_capacity(wavelengths_nm.len());
    let mut layers = Vec::with_capacity(grid.stack.layers.len());
    for (i, &wavelength) in wavelengths_nm.iter().enumerate() {
        layers.clear();
        layers.extend(grid.stack.layers.iter().map(|l| Layer {
            index: l.index[i],
            thickness_nm: l.thickness_nm,
        }));
        let stack = Stack {
            incident: grid.stack.incident[i],
            substrate: grid.stack.substrate[i],
            layers: &layers,
        };
        let at = |pol| solve(&stack, incoherent, wavelength, grid.angle.at(i), pol);
        result.s.push(at(Polarization::S));
        result.p.push(at(Polarization::P));
    }
    Ok(result)
}

/// Boundary of the next incoherent layer and the powers looking through it
/// toward the substrate, including both traversals for reflected light.
struct Rear {
    boundary: Vec2,
    transparent: bool,
    r: f64,
    t: f64,
    // Signed 1 - r, retained even if a mirror's reflectance rounds to 1.
    escape: f64,
}

struct Ray {
    wavelength_nm: f64,
    pol: Polarization,
    n0: Complex64,
    angle: Incidence,
}

pub(crate) fn solve(
    stack: &Stack<'_>,
    incoherent: &[bool],
    wavelength_nm: f64,
    angle_deg: f64,
    pol: Polarization,
) -> Rta {
    let a = Incidence::new(angle_deg);
    let n0 = stack.incident;
    let ray = Ray {
        wavelength_nm,
        pol,
        n0,
        angle: a,
    };
    let exit_cos = snell_cos_theta(n0, a, stack.substrate);
    let mut rear = Rear {
        boundary: substrate_vector(stack.substrate, exit_cos, pol),
        transparent: stack.substrate.im == 0.0,
        r: 0.0,
        t: 1.0,
        escape: 1.0,
    };
    let mut end = stack.layers.len();
    for (i, &layer) in stack.layers.iter().enumerate().rev() {
        if !incoherent[i] || layer.thickness_nm.is_nan() || layer.thickness_nm <= 0.0 {
            continue;
        }
        let (boundary, log_pass) = ray.slab(layer);
        let pass = log_pass.exp();
        let (r, t, escape) = if pass == 0.0 {
            (0.0, 0.0, 1.0)
        } else {
            let (powers, escape) = ray.prepend(&stack.layers[i + 1..end], boundary.y, rear);
            let round_trip = pass * pass;
            // Even when the pass rounds to 1, its loss can be comparable
            // with the transmission of a highly reflecting coating.
            let round_trip_loss = -(2.0 * log_pass).exp_m1();
            (
                round_trip * powers.reflectance,
                pass * powers.transmittance,
                round_trip_loss + round_trip * escape,
            )
        };
        rear = Rear {
            boundary,
            transparent: layer.index.im == 0.0,
            r,
            t,
            escape,
        };
        end = i;
    }
    let eta0 = admittance(n0, incident_cos_theta(n0, a), pol);
    ray.prepend(&stack.layers[..end], eta0, rear).0
}

impl Ray {
    fn slab(&self, layer: Layer) -> (Vec2, f64) {
        let n = layer.index;
        // Compare indices directly. The grazing-incidence form of Snell's
        // law can leave a residual cosine at critical. An index-matched
        // plate keeps the incident cosine even when sin(theta) rounds to 1.
        let transverse = (self.n0.re * self.angle.sin0).abs();
        // sin(30 degrees) can round just below 1/2. Allow one relative
        // machine epsilon in the comparison with the transverse index.
        let cutoff = n.im == 0.0 && n.re != self.n0.re && n.re - transverse <= f64::EPSILON * n.re;
        let cosine = if cutoff && n.re >= transverse {
            ZERO
        } else {
            snell_cos_theta(self.n0, self.angle, n)
        };
        let boundary = substrate_vector(n, cosine, self.pol);
        let log_pass = if cutoff || transmitted_flux(boundary) == 0.0 {
            f64::NEG_INFINITY
        } else if n.im == 0.0 {
            0.0
        } else {
            -4.0 * PI * (n * cosine).im * layer.thickness_nm / self.wavelength_nm
        };
        (boundary, log_pass)
    }

    /// Signed 1 - R. Traverse the films starting at the exit boundary.
    fn escape<'a>(
        &self,
        c: &Coefficients,
        lossless: bool,
        mut field: Vec2,
        films: impl Iterator<Item = &'a Layer>,
    ) -> f64 {
        let eta = c.incident_admittance;
        let difference = 1.0 - c.rta.reflectance;
        // Macleod, p. 61, Eq. 2.166. The exit medium may itself absorb.
        if lossless && eta.im == 0.0 {
            return c.rta.transmittance;
        }
        if difference.abs() >= CANCELLATION_LIMIT {
            return difference;
        }
        // Macleod, p. 44, Eq. 2.120. Carry normal flux through clear films
        // to avoid cancellation in Re(B conj(C)) at the mirror entrance.
        let mut flux = transmitted_flux(field);
        for layer in films.filter(|l| l.thickness_nm > 0.0) {
            let n = layer.index;
            let cosine = snell_cos_theta(self.n0, self.angle, n);
            let (m, excess) =
                layer_matrix(n, layer.thickness_nm, self.wavelength_nm, cosine, self.pol);
            field = m.apply(field);
            let scale = field
                .x
                .re
                .abs()
                .max(field.x.im.abs())
                .max(field.y.re.abs())
                .max(field.y.im.abs());
            field.x /= scale;
            field.y /= scale;
            flux = if n.im == 0.0 {
                // An evanescent film can also have a held matrix scale.
                flux * (-2.0 * excess).exp() / (scale * scale)
            } else {
                transmitted_flux(field)
            };
        }
        // Expanding 1 - |(eta B - C)/(eta B + C)|² (Macleod Eq. 2.112)
        // retains the imaginary part of B conj(C) for absorbing incidence.
        let admitted = eta.re * flux - eta.im * (field.x * field.y.conj()).im;
        4.0 * admitted / (eta * field.x + field.y).norm_sqr()
    }

    /// Sum the returning beams without dividing by the transmission of a slab or coating.
    fn prepend(&self, layers: &[Layer], eta: Complex64, rear: Rear) -> (Rta, f64) {
        let lossless = !layers
            .iter()
            .any(|l| l.thickness_nm > 0.0 && l.index.im != 0.0);
        let films = layers.iter().map(|l| (l.index, l.thickness_nm));
        let mut product = layer_product(self.wavelength_nm, self.angle, self.pol, self.n0, films);
        let front = finish(&product, eta, rear.boundary);
        let mut reflectance = front.rta.reflectance;
        let mut weight = front.rta.transmittance;
        let mut escape = self.escape(&front, lossless, rear.boundary, layers.iter().rev());
        if weight > 0.0 && rear.r > 0.0 {
            // Swapping the diagonal entries reverses the order of multiplication
            // and leaves each film matrix unchanged (Macleod Eq. 2.111). The real
            // scale factor is therefore identical for the two directions.
            std::mem::swap(&mut product.m.a, &mut product.m.d);
            let exit = Vec2 { x: ONE, y: eta };
            let reverse = finish(&product, rear.boundary.y, exit);
            let direct = 1.0 - reverse.rta.reflectance * rear.r;
            let denominator = if rear.transparent || direct.abs() < CANCELLATION_LIMIT {
                self.escape(&reverse, lossless, exit, layers.iter())
                    + reverse.rta.reflectance * rear.escape
            } else {
                direct
            };
            if denominator > 0.0 {
                weight /= denominator;
                let returned = rear.r * reverse.rta.transmittance;
                reflectance += weight * returned;
                // For a lossless block, subtract the returning power from its
                // transmission. With a clear spacer D - R_rear T_rev = E_rear.
                escape = if !lossless || eta.im != 0.0 {
                    escape - weight * returned
                } else if rear.transparent {
                    weight * rear.escape
                } else {
                    front.rta.transmittance * (1.0 - returned / denominator)
                };
            } else {
                weight = 0.0;
            }
        }
        let transmittance = weight * rear.t;
        // Only the front block's reflection interferes with the incident wave.
        let absorptance = layer_absorptance(reflectance, transmittance, eta, front.reflection);
        let powers = Rta {
            reflectance,
            transmittance,
            absorptance: absorptance.max(0.0),
        };
        (powers, escape)
    }
}
