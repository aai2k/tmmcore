//! Transfer-matrix kernel for absorbing, dispersive layers in s and p light at
//! any angle. Coherent stacks give amplitudes and powers. Stacks with thick
//! incoherent layers give powers.
//!
//! Start with [`rta`] or [`rta_spectrum`]. A [`Stack`] lists the layers
//! from the incident side to the substrate. [`GridValues`] supplies either
//! a constant or one sample per wavelength. For a plate or several thick
//! layers, use [`rta_mixed`] or [`rta_spectrum_mixed`]. For one linear
//! polarization of a coherent band, use [`rta_spectrum_polarized`].
//! For repeated calculations with different thicknesses, start with
//! [`prepare_rta_spectrum`] or [`prepare_rta_spectrum_mixed`].
//!
//! [`jacobian`], [`hessian`] and [`needle_scan`] give exact thickness
//! derivatives. [`ellipsometry`] and [`ellipsometry_jacobian`] give Psi
//! and Delta and their thickness derivatives from ordinary complex indices.
//! [`phase`] and [`phase_jacobian`] use [`Jet`] for the
//! dispersion of the refractive indices. [`monitor_curve`],
//! [`deposition_spectra`] and [`growing_stack`] model a coating as its
//! layers are deposited.
//!
//! [`coefficients`], [`field_profile`] and [`interface_admittances`]
//! expose amplitudes, the electric field and the admittance at each interface.
//! [`coefficient_jets`] and [`coefficient_thickness_jets`] give complex r and t
//! as Taylor jets in angular frequency, with optional thickness derivatives.
//!
//! # Example
#![doc = concat!("```rust\n", include_str!("../examples/quarter_wave.rs"), "```")]
//!
//! # Conventions
//!
//! - Complex index `n + ik`, with `k > 0` for an absorbing medium.
//! - Time factor `exp(-i w t)`: a wave `exp(i(kz - w t))` decays for `k > 0`.
//! - The characteristic matrix of a layer is
//!   `[[cos d, -i sin d / eta], [-i eta sin d, cos d]]`, with `-i` on the
//!   off-diagonals. It is the complex conjugate of Macleod's matrix (Thin-Film
//!   Optical Filters 5th ed., Eq. 2.111), whose index is `n - ik` with time factor
//!   `exp(+i w t)`. R, T and A are the same in both; the phase of r or t here,
//!   `atan2(Im, Re)`, is the negative of Macleod's.
//! - Tilted admittance `n cos(theta)` for s and `n / cos(theta)` for p
//!   (Macleod 5th ed., Section 9.2), so `r_p = r_s` at normal incidence. This is
//!   the opposite sign to the Fresnel `r_p` of Born and Wolf.
//! - Wavelengths and thicknesses in nm, angles in degrees from the normal.
//! - Every medium's angle follows from the real invariant `Re(n0) sin(theta0)`.
//!   For an absorbing incident medium the
//!   transmittance carries the complex incident admittance (Macleod Eq. 2.83), so
//!   `R + T` over lossless layers departs from 1 by the interference of the
//!   incident and reflected waves in that medium, and the absorptance of the
//!   layers is `1 - R - T + 2 (Im eta0 / Re eta0) Im r`.
//! - A layer whose thickness is not positive, NaN included, is absent.
//! - A layer opaque enough that `|Im delta|` passes 50 enters the product short
//!   by a real factor, whose log is carried for t and T, so T stays right down to
//!   values far below 1e-100.
//!
//! All arithmetic is `f64`.

mod admittance;
mod arith;
mod derivatives;
mod ellipsometry;
mod error;
mod field;
mod grid;
mod growing;
mod jet;
#[cfg(target_arch = "x86_64")]
mod lanes;
mod layer;
mod mixed;
mod phase;
mod phase_api;
mod power_api;
mod prepared;
mod spectrum;
mod stack;

pub use admittance::{InterfaceAdmittances, LayerAdmittance, interface_admittances};
pub use derivatives::{
    Hessian, HessianSpectrum, Jacobian, JacobianSpectrum, NeedleScan, RtaDerivative,
    thickness_hessian, thickness_jacobian,
};
pub use ellipsometry::{
    DeltaConvention, Ellipsometry, EllipsometryJacobian, EllipsometryJacobianSpectrum,
    EllipsometryOptions, EllipsometrySpectrum, ellipsometry, ellipsometry_jacobian,
    ellipsometry_jacobian_spectrum, ellipsometry_spectrum,
};
pub use error::{Location, TmmError};
pub use field::{FieldProfile, field_profile};
pub use grid::{GridValues, SpectralStack};
pub use growing::{
    GrowingStack, MonitorOptions, MonitorSample, SurfacePowers, deposition_spectra, growing_stack,
    monitor_curve,
};
pub use jet::{JET_ORDER, Jet};
pub use num_complex::Complex64;
pub use phase::coefficient_phase as coefficient_phase_dispersion;
pub use phase::omega_from_wavelength_nm as omega_from_lambda_nm;
pub use phase::{
    C_NM_PER_FS, CoefficientJets, CoefficientThicknessJets, JetLayer, JetStack, Phase,
    PhaseDerivatives, PhaseDispersion, PhaseJacobian, PhaseWithDerivatives, coefficient_jets,
    coefficient_phase, coefficient_phase_thickness_derivatives, coefficient_thickness_jets,
    omega_from_wavelength_nm, phase_dispersion, phase_thickness_jacobian,
};
pub use phase_api::{
    PhaseGridOptions, PhaseIncidence, PhaseOptions, phase, phase_jacobian, phase_jacobian_spectrum,
    phase_spectrum,
};
pub use power_api::{
    NeedleOptions, PowerPolarization, RtaOptions, RtaSpectrum, hessian, hessian_spectrum, jacobian,
    jacobian_spectrum, needle_scan, needle_scan_spectrum, rta, rta_mixed, rta_spectrum,
    rta_spectrum_mixed, rta_spectrum_polarized,
};
pub use prepared::{PreparedRtaSpectrum, prepare_rta_spectrum, prepare_rta_spectrum_mixed};
pub use spectrum::{GridLayer, GridStack, PolarizedSpectrum, Spectrum, spectrum};
pub use stack::{Coefficients, Layer, Polarization, Rta, Stack, coefficients};

/// Single-polarization derivative calls with pre-sampled inputs.
pub mod kernel {
    pub use crate::derivatives::{
        hessian_spectrum, jacobian_spectrum, needle_scan, needle_scan_spectrum,
    };
}
