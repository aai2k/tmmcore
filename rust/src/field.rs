//! The electric field through a stack at unit incident wave amplitude, split
//! into the component along the layers and the one normal to them. Conventions are those at the top of `lib.rs`.
//!
//! # Method
//!
//! Right-partial field vectors (Macleod 5th ed., p. 42, Eq. 2.113): `EH[N] = [1,
//! eta_s]` at the substrate and `EH[k] = M_k EH[k+1]` at the end of layer `k`, with
//! the substrate's tangential field normalised to 1. At a depth `z` into layer `k`
//! the field is `M(d - z) EH[k+1]` for the thickness `d - z` that remains. The
//! characteristic matrix carries the tangential components of E and H (Macleod,
//! Admittance Loci: B and C are the normalised total tangential electric and
//! magnetic fields), so `t = 2 eta_0 / (eta_0 B + C)` is a ratio of tangential
//! amplitudes. Normalising by `|t|^2` alone measures the field against the
//! tangential part of the incident beam; for p-polarization that is `|cos theta_0|`
//! of the whole of it, which one more factor removes.
//!
//! The component normal to the layers follows from the tangential magnetic field. For
//! p-polarization H lies along the layers; with `E_full` the whole field in a medium
//! of index `n`, `H = n E_full` in units of the free-space admittance and the normal
//! component is `E_full sin(theta)`, so
//!
//! `E_normal = (sin theta / n) H = (q / n^2) H`,
//!
//! where `q = Re(n_0) sin(theta_0)` is the invariant Snell's law is applied through.
//! The normal component steps across an interface, since n does; the tangential one
//! does not. For s-polarization, and for p at normal incidence, it is zero.
//!
//! At oblique incidence the p-polarized field vector sweeps an ellipse over the
//! optical cycle, and its semi-major axis is the largest field the material sees,
//! which is what intrinsic damage follows (Macleod, Laser Damage). With `a^2 + b^2 =
//! |E_t|^2 + |E_n|^2` and `a^2 - b^2 = |E_t^2 + E_n^2|`,
//!
//! `a^2 = (|E_t|^2 + |E_n|^2 + |E_t^2 + E_n^2|) / 2`.
//!
//! With no normal component the
//! resultant is `|E_t|^2` as it stands, so linearly polarized curves are the
//! component they are made of, to the bit.
//!
//! # Scale
//!
//! Each field carries the log of the common real factor removed from its
//! layers and its vector. Restore the difference from the front field's log
//! before squaring so that a very small intensity can still be represented.

use crate::arith::{self, Mat2, Vec2, ZERO};
use crate::error::TmmError;
use crate::layer::{
    Incidence, admittance, incident_cos_theta, layer_matrix, snell_cos_theta, substrate_vector,
};
use crate::stack::{Polarization, Product, Stack, check_point};
use num_complex::Complex64;

/// A remaining thickness below this is the back interface of the layer.
const BACK_INTERFACE_NM: f64 = 1e-10;

/// The field through a stack at one wavelength, angle and polarization.
#[derive(Clone, Debug, PartialEq)]
pub struct FieldProfile {
    /// Depth from the front of the first layer, in nm, in increasing order. Where two
    /// layers meet, the last sample of the first and the first of the second are
    /// one point.
    pub z_nm: Vec<f64>,
    /// Squared semi-major axis of the ellipse traced by the local electric field.
    pub e2: Vec<f64>,
    /// `|E_t|^2`, along the layers.
    pub e2_tangential: Vec<f64>,
    /// `|E_n|^2`, normal to them.
    pub e2_normal: Vec<f64>,
    /// Where each layer begins in nm, and at the end where the last one stops.
    pub layer_bounds_nm: Vec<f64>,
    /// Layers of positive thickness, the ones sampled.
    pub layer_count: usize,
}

/// The tangential field is `[E, H] * exp(log_scale)` relative to the substrate.
/// A common scale cancels from H / E.
#[derive(Clone, Copy)]
pub(crate) struct Field {
    pub eh: Vec2,
    log_scale: f64,
}

impl Field {
    pub fn new(eh: Vec2) -> Self {
        Self { eh, log_scale: 0.0 }
    }

    pub fn through(self, (matrix, excess): (Mat2, f64)) -> Self {
        let mut eh = matrix.apply(self.eh);
        let mut log_scale = self.log_scale + excess;
        let peak =
            eh.x.re
                .abs()
                .max(eh.x.im.abs())
                .max(eh.y.re.abs())
                .max(eh.y.im.abs());
        if peak > arith::RESCALE_THRESHOLD {
            let inverse = 1.0 / peak;
            eh.x *= inverse;
            eh.y *= inverse;
            log_scale += peak.ln();
        }
        Self { eh, log_scale }
    }
}

/// Accumulated samples and the normalization for the incident field.
struct Sampler {
    polarization: Polarization,
    /// `Re(n_0) sin(theta_0)`.
    invariant: f64,
    /// `|t|^2`, times `|cos theta_0|^2` for p, which puts the field on "incident = 1".
    scale: f64,
    front_log_scale: f64,
    out: FieldProfile,
}

/// `|z|^2` as `re^2 + im^2`.
fn abs2(z: Complex64) -> f64 {
    z.re * z.re + z.im * z.im
}

/// Squared semi-major axis of the ellipse the field vector traces.
fn resultant_e_squared(tangential: Complex64, normal: Complex64) -> f64 {
    let t = abs2(tangential);
    let n = abs2(normal);
    if n == 0.0 {
        return t;
    }
    let sum = tangential * tangential + normal * normal;
    (t + n + sum.re.hypot(sum.im)) / 2.0
}

impl Sampler {
    /// At a shared interface, use the index of the layer on the incident side.
    fn push(&mut self, field: Field, index: Complex64, z: f64) {
        let factor = (field.log_scale - self.front_log_scale).exp();
        let tangential = field.eh.x * factor;
        let normal = match self.polarization {
            Polarization::P if self.invariant != 0.0 => {
                arith::div(Complex64::new(self.invariant, 0.0), index * index)
                    * (field.eh.y * factor)
            }
            _ => ZERO,
        };
        self.out.z_nm.push(z);
        self.out
            .e2
            .push(resultant_e_squared(tangential, normal) * self.scale);
        self.out.e2_tangential.push(abs2(tangential) * self.scale);
        self.out.e2_normal.push(abs2(normal) * self.scale);
    }
}

/// A layer of the stack with its angle.
struct FieldLayer {
    index: Complex64,
    thickness_nm: f64,
    cos_theta: Complex64,
}

fn boundary_fields(
    layers: &[FieldLayer],
    substrate: Vec2,
    wavelength_nm: f64,
    pol: Polarization,
) -> Vec<Field> {
    let mut full = Product::new();
    let mut held = Vec::with_capacity(layers.len());
    for l in layers {
        let layer = layer_matrix(l.index, l.thickness_nm, wavelength_nm, l.cos_theta, pol);
        full.append(layer);
        held.push(layer);
    }
    let mut fields = vec![Field::new(substrate); layers.len() + 1];
    for k in (0..layers.len()).rev() {
        fields[k] = fields[k + 1].through(held[k]);
    }

    // Keep the coefficient kernel's multiplication order unless its matrix
    // was rescaled. Then use the same normalization as the sampled vectors.
    if full.rescaled == 0.0 {
        fields[0] = Field {
            eh: full.m.apply(substrate),
            log_scale: full.log_scale,
        };
    }
    fields
}

/// The electric field through `stack`. `points_per_layer` counts subdivisions
/// of each layer of positive thickness. Shared interfaces appear once, so the
/// sample count is `1 + max(points_per_layer, 2) * active_layer_count`.
/// A bare substrate has one sample on its surface.
///
/// `wavelength_nm` and `angle_deg` are as for [`crate::coefficients`]. The incident
/// amplitude is one, with tangential E of 1 in s and `cos(theta_0)` in p. In an
/// absorbing incident medium the incident p ellipse can have `e2 != 1`.
pub fn field_profile(
    wavelength_nm: f64,
    angle_deg: f64,
    pol: Polarization,
    stack: &Stack<'_>,
    points_per_layer: usize,
) -> Result<FieldProfile, TmmError> {
    check_point(wavelength_nm, angle_deg, stack)?;

    let a = Incidence::new(angle_deg);
    let n0 = stack.incident;
    let cos_theta0 = incident_cos_theta(n0, a);
    let cos_theta_s = snell_cos_theta(n0, a, stack.substrate);
    let substrate = substrate_vector(stack.substrate, cos_theta_s, pol);
    let eta0 = admittance(n0, cos_theta0, pol);

    // A thickness that is not positive, NaN included, is absent.
    let layers: Vec<FieldLayer> = stack
        .layers
        .iter()
        .filter(|l| l.thickness_nm > 0.0)
        .map(|l| FieldLayer {
            index: l.index,
            thickness_nm: l.thickness_nm,
            cos_theta: snell_cos_theta(n0, a, l.index),
        })
        .collect();
    let count = layers.len();

    let fields = boundary_fields(&layers, substrate, wavelength_nm, pol);
    let front = fields[0];
    let t = arith::div(
        Complex64::new(2.0, 0.0) * eta0,
        eta0 * front.eh.x + front.eh.y,
    );
    let scale = abs2(t)
        * match pol {
            Polarization::P => abs2(cos_theta0),
            Polarization::S => 1.0,
        };

    let mut bounds = vec![0.0];
    for l in &layers {
        bounds.push(bounds[bounds.len() - 1] + l.thickness_nm);
    }

    let mut sampler = Sampler {
        polarization: pol,
        invariant: n0.re * a.sin0,
        scale,
        front_log_scale: front.log_scale,
        out: FieldProfile {
            z_nm: Vec::new(),
            e2: Vec::new(),
            e2_tangential: Vec::new(),
            e2_normal: Vec::new(),
            layer_bounds_nm: bounds.clone(),
            layer_count: count,
        },
    };
    let points = points_per_layer.max(2);
    for (k, layer) in layers.iter().enumerate() {
        let back = fields[k + 1];
        // After the first layer, the previous sample already covers the front interface.
        for p in usize::from(k > 0)..=points {
            let into = (p as f64 / points as f64) * layer.thickness_nm;
            let remaining = layer.thickness_nm - into;
            let field = if remaining < BACK_INTERFACE_NM {
                back
            } else {
                back.through(layer_matrix(
                    layer.index,
                    remaining,
                    wavelength_nm,
                    layer.cos_theta,
                    pol,
                ))
            };
            sampler.push(field, layer.index, bounds[k] + into);
        }
    }
    // No layer of positive thickness: one sample on the bare substrate surface.
    if count == 0 {
        sampler.push(fields[0], stack.substrate, 0.0);
    }
    Ok(sampler.out)
}
