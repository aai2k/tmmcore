"""
tmmcore: transfer-matrix optics of thin-film stacks, with exact analytic
derivatives.

Every call takes a stack, a wavelength in nm or an array of them, and
keyword options:

    rta, rta_spectrum                           R, T and A
    rta_mixed, rta_spectrum_mixed               R, T and A with a separate mask of incoherent layers
    rta_spectrum_polarized                      coherent R, T and A for one polarization
    prepare_rta_spectrum                        reuse a wavelength grid and indices for new thicknesses
    prepare_rta_spectrum_mixed                  same with a separate mask of incoherent layers
    coefficients                               complex r and t, incident admittance and R, T and A
    interface_admittances                      admittance at every interface and each layer's phase
    field_profile                              electric field intensity against depth
    jacobian, jacobian_spectrum                 with their thickness derivatives
    hessian, hessian_spectrum                   and the second derivatives
    needle_scan, needle_scan_spectrum           their derivatives for a thin layer inserted
    ellipsometry, ellipsometry_spectrum         reflection Ψ and Δ in degrees
    ellipsometry_jacobian, ellipsometry_jacobian_spectrum
                                               with their thickness derivatives in degrees/nm
    phase, phase_spectrum                       phase, GD, GDD and TOD of r and t
    phase_jacobian, phase_jacobian_spectrum     with their thickness derivatives
    coefficient_jets                           r, t and boundary admittances as frequency jets
    coefficient_thickness_jets                 with thickness derivatives of r and t
    monitor_curve                               a layer growing on the stack, at one wavelength
    deposition_spectra                          the spectra after each layer is deposited
    growing_stack                               a layer growing on the stack, over a grid

    stack = {"incident": 1.0, "substrate": 1.52,
             "layers": [{"n": 2.35, "d": 58.5}, {"n": 1.46, "d": 94.2}]}
    tmmcore.rta_spectrum(stack, numpy.linspace(400, 800, 401))["R"]

A layer is {"n", "k", "d"} with d in nm, ñ = n + ik, k optional; n may be
complex instead. In rta, rta_spectrum and prepare_rta_spectrum, set
"incoherent": True on a layer to sum the passes through it in intensity.
The mixed calls take a separate
list of booleans, one per layer, after the stack. All other calls require
coherent layers. `angle` is the angle of incidence in degrees from the normal,
0 when left out. `pol` is "s", "p" or "avg" (the default, the mean of the two)
in the R/T, R/T derivative and needle calls. rta_spectrum_polarized requires
"s" or "p" at any angle. The phase, coefficient, admittance and field calls
take "s" or "p" and may leave it out at normal incidence. In
place of `angle` the phase calls take `sine`, the sine of the angle of
incidence as a jet. The needle calls take `candidates`, the materials they try
inserting, each an index given as a medium is, and `fractions`, where inside
each layer they also try them. The jet calls (jet.py) build the dispersive
index jets the phase calls take.

Ellipsometry always uses both polarizations. Its `delta_convention` is
"reversed" by default or "azzam" for the opposite sign of Δ.

coefficient_phase_dispersion reads the phase quantities from a coefficient
jet. coefficient_phase_thickness_derivatives reads their derivatives from
the coefficient and its thickness jets.

The monitoring calls (growing.py) take `angle` only, and return s and p
together, with the reflectance of the coated surface seen from the substrate
side: {"Rs", "Ts", "Rp", "Tp", "Rrs", "Rrp"}. monitor_curve also takes `top`,
the growing layer's index, and `thicknesses`, the thicknesses of it to
sample. deposition_spectra deposits the layers from the substrate outward,
the last one listed first.
"""

from .derivatives import (
    hessian, hessian_spectrum, jacobian, jacobian_spectrum, needle_scan, needle_scan_spectrum,
)
from .ellipsometry import (
    ellipsometry, ellipsometry_jacobian, ellipsometry_jacobian_spectrum, ellipsometry_spectrum,
)
from .growing import deposition_spectra, growing_stack, monitor_curve
from .jet import (
    jet_add, jet_clamp_imaginary, jet_clamp_real_minimum, jet_compose, jet_constant, jet_cos,
    jet_derivatives, jet_divide, jet_exp, jet_from_derivatives, jet_is_finite, jet_log, jet_multiply,
    jet_power, jet_real_part, jet_reciprocal, jet_scale, jet_sin, jet_sin_cos, jet_sqrt, jet_subtract,
    jet_with_imaginary_part, wavelength_omega_jet,
)
from .optics import coefficients, field_profile, interface_admittances
from .phase import (
    coefficient_jets, coefficient_phase_dispersion, coefficient_phase_thickness_derivatives,
    coefficient_thickness_jets, omega_from_lambda_nm, phase, phase_jacobian, phase_jacobian_spectrum, phase_spectrum,
)
from .rta import rta, rta_mixed, rta_spectrum, rta_spectrum_mixed, rta_spectrum_polarized
from .prepared import PreparedRtaSpectrum, prepare_rta_spectrum, prepare_rta_spectrum_mixed

__all__ = [
    "rta", "rta_spectrum", "rta_mixed", "rta_spectrum_mixed", "rta_spectrum_polarized",
    "PreparedRtaSpectrum", "prepare_rta_spectrum", "prepare_rta_spectrum_mixed",
    "coefficients", "interface_admittances", "field_profile",
    "jacobian", "jacobian_spectrum", "hessian", "hessian_spectrum",
    "needle_scan", "needle_scan_spectrum",
    "ellipsometry", "ellipsometry_spectrum", "ellipsometry_jacobian", "ellipsometry_jacobian_spectrum",
    "phase", "phase_spectrum", "phase_jacobian", "phase_jacobian_spectrum", "omega_from_lambda_nm",
    "coefficient_jets", "coefficient_thickness_jets",
    "coefficient_phase_dispersion", "coefficient_phase_thickness_derivatives",
    "monitor_curve", "deposition_spectra", "growing_stack",
    "jet_constant", "jet_from_derivatives", "jet_derivatives", "jet_add", "jet_subtract", "jet_scale",
    "jet_multiply", "jet_reciprocal", "jet_divide", "jet_sqrt", "jet_exp", "jet_log", "jet_power",
    "jet_sin_cos", "jet_sin", "jet_cos", "jet_compose", "wavelength_omega_jet", "jet_with_imaginary_part",
    "jet_real_part", "jet_clamp_real_minimum", "jet_clamp_imaginary", "jet_is_finite",
]
