"""
Phase, group delay (GD), group delay dispersion (GDD) and third-order
dispersion (TOD) of the reflected and transmitted amplitudes, and their
thickness derivatives, at one wavelength and over a grid.

The quantities are derivatives in angular frequency ω, carried exactly
through the stack as Taylor jets (jet.py). The phase is in radians with
Macleod's sign convention; GD, GDD and TOD are in fs, fs² and fs³.
"""

import math

import numpy as np

from . import _options, _stack
from ._library import lib
from ._stack import address

_QUANTITIES = ["phase_rad", "gd", "gdd", "tod", "magnitude_squared"]
_THICKNESS_FIELDS = ["phase_deg", "gd", "gdd", "tod", "log_magnitude_squared"]
_DERIVATIVES = ["d_" + key for key in _THICKNESS_FIELDS]


def omega_from_lambda_nm(lambda_nm):
    """Angular frequency in rad/fs of a vacuum wavelength in nm, ω = 2πc/λ."""
    lambdas = np.array(lambda_nm, dtype=np.float64, order="C")
    out = np.empty(lambdas.shape)
    lib.tmm_omega_from_lambda_nm(address(lambdas), lambdas.size, address(out))
    return float(out) if out.ndim == 0 else out


# One side of a point result; the kernel writes NaN where the coefficient is
# exactly zero and has no phase.
def _side(values):
    if math.isnan(values[4]):
        return None
    side = {key: float(value) for key, value in zip(_QUANTITIES, values)}
    return {"phase_rad": side["phase_rad"], "phase_deg": side["phase_rad"] * 180 / math.pi, **side}


def _coefficient_jets(stack, wavelength, options, with_derivatives):
    lam = _options.read_wavelength(wavelength)
    theta, sine, code = _options.read_phase_options(*options)
    n0, ns, layers, thick = _stack.point_jet_stack(stack)
    kernel = lib.tmm_coefficient_thickness_jets if with_derivatives else lib.tmm_coefficient_jets
    # Two complex jets, one real scale, then the two admittance jets.
    out = np.empty(33)
    outputs = [out]
    if with_derivatives:
        derivatives = np.empty((2, len(thick), 4), dtype=np.complex128)
        outputs.append(derivatives)
    kernel(lam, theta, code, address(n0), address(ns), address(layers), address(thick), len(thick),
           omega_from_lambda_nm(lam), _stack.optional_address(sine), *map(address, outputs))
    result = {
        "reflection": out[:8].view(np.complex128).copy(),
        "transmission": out[8:16].view(np.complex128).copy(),
        "transmission_log_scale": float(out[16]),
    }
    if with_derivatives:
        result["reflection_thickness"] = derivatives[0].copy()
        result["transmission_thickness"] = derivatives[1].copy()
    result["incident_eta"] = out[17:25].view(np.complex128).copy()
    result["substrate_eta"] = out[25:].view(np.complex128).copy()
    return result


def coefficient_jets(stack, wavelength, *, pol=None, angle=None, sine=None):
    """
    Reflection and transmission amplitude jets at one wavelength, with the
    arguments of phase(). Returns "reflection", "transmission", "incident_eta"
    and "substrate_eta" as complex arrays of shape (4,). The last two are
    the optical admittances of the incident medium and the substrate.

    For opaque layers, pass the real "transmission_log_scale" along with
    "transmission" to coefficient_phase_dispersion to recover its squared magnitude.
    """
    return _coefficient_jets(stack, wavelength, (angle, sine, pol), with_derivatives=False)


def coefficient_thickness_jets(stack, wavelength, *, pol=None, angle=None, sine=None):
    """
    The result of coefficient_jets with "reflection_thickness" and
    "transmission_thickness", each an (N, 4) array of derivative jets per
    nm of layer thickness. Transmission and its derivatives share the scale.
    """
    return _coefficient_jets(stack, wavelength, (angle, sine, pol), with_derivatives=True)


def _coefficient_jet(value):
    jet = _stack.numeric_array(value, (4,), complex_allowed=True)
    if jet is None:
        raise TypeError("coefficient_jet must be a jet of 4 complex numbers")
    return np.ascontiguousarray(jet, dtype=np.complex128)


def coefficient_phase_dispersion(coefficient_jet, log_scale=0):
    """
    Read one side of phase() from a coefficient jet. For transmission use
    log_scale=transmission_log_scale. A zero coefficient gives None.
    """
    coefficient = _coefficient_jet(coefficient_jet)
    if not _stack.is_real(log_scale):
        raise TypeError("log_scale must be a real number")
    out = np.empty(5)
    lib.tmm_coefficient_phase_dispersion(address(coefficient), float(log_scale), address(out))
    return _side(out)


def coefficient_phase_thickness_derivatives(coefficient_jet, thickness_jets):
    """
    Read thickness derivatives from one coefficient and its (N, 4) array of
    derivative jets. Returns "phase_deg", "gd", "gdd", "tod" and
    "log_magnitude_squared", each an array of N derivatives per nm.
    Returns None if thickness_jets is None.
    """
    if thickness_jets is None:
        return None
    coefficient = _coefficient_jet(coefficient_jet)
    jets = _stack.as_array(thickness_jets)
    if jets is not None and jets.shape == (0,):
        jets = jets.reshape(0, 4)
    if jets is None or jets.ndim != 2 or jets.shape[1] != 4 or not np.issubdtype(jets.dtype, np.number):
        raise TypeError("thickness_jets must be an (N, 4) array of jets")
    jets = np.ascontiguousarray(jets, dtype=np.complex128)
    out = np.empty((5, len(jets)))
    lib.tmm_coefficient_phase_thickness_derivatives(address(coefficient), address(jets), len(jets), address(out))
    return {key: values.copy() for key, values in zip(_THICKNESS_FIELDS, out)}


def phase(stack, wavelength, *, pol=None, angle=None, sine=None):
    """
    Phase, GD, GDD and TOD of r and t at one wavelength.

    Takes the arguments of rta, with pol "s" or "p", which may be left out at
    normal incidence, and each index as a number or a jet (jet.py). In place
    of angle it takes sine, the sine of the angle of incidence as a jet, for
    an angle held fixed outside a dispersive incident medium. Returns
    {"r", "t"}, each {"phase_rad", "phase_deg", "gd", "gdd", "tod",
    "magnitude_squared"}, or None where the coefficient is exactly zero.
    """
    lam = _options.read_wavelength(wavelength)
    theta, sine, code = _options.read_phase_options(angle, sine, pol)
    n0, ns, layers, thick = _stack.point_jet_stack(stack)
    out = np.empty(10)
    lib.tmm_phase(lam, theta, code, address(n0), address(ns), address(layers), address(thick), len(thick),
                  omega_from_lambda_nm(lam), _stack.optional_address(sine), address(out))
    return {"r": _side(out[:5]), "t": _side(out[5:])}


def phase_jacobian(stack, wavelength, *, pol=None, angle=None, sine=None):
    """
    The phase quantities of phase() at one wavelength with their thickness
    derivatives: "d_phase_deg", "d_gd", "d_gdd", "d_tod" and
    "d_log_magnitude_squared", each an array of N, one per layer.
    """
    lam = _options.read_wavelength(wavelength)
    theta, sine, code = _options.read_phase_options(angle, sine, pol)
    n0, ns, layers, thick = _stack.point_jet_stack(stack)
    out = np.empty((2, 5))
    deriv = np.empty((2, 5, len(thick)))
    lib.tmm_phase_jacobian(lam, theta, code, address(n0), address(ns), address(layers), address(thick),
                           len(thick), omega_from_lambda_nm(lam), _stack.optional_address(sine), address(out),
                           address(deriv))

    def side(index):
        base = _side(out[index])
        if base is None:
            return None
        return {**base, **{key: deriv[index, q].copy() for q, key in enumerate(_DERIVATIVES)}}

    return {"r": side(0), "t": side(1)}


def _phase_grid(stack, wavelengths, options, with_derivatives):
    kernel = lib.tmm_phase_jacobian_spectrum if with_derivatives else lib.tmm_phase_spectrum
    lambdas = _options.read_wavelengths(wavelengths)
    n_lam = len(lambdas)
    angles, sines, code = _options.read_phase_options(*options, n_lam)
    n0, ns, table, thick = _stack.grid_jet_stack(stack, n_lam)
    omegas = omega_from_lambda_nm(lambdas)
    # Per wavelength the kernel writes the five quantities of r, then of t,
    # and the derivatives as [side][quantity][layer].
    outs = [np.empty((n_lam, 2, 5))] + ([np.empty((n_lam, 2, 5, len(thick)))] if with_derivatives else [])
    kernel(address(lambdas), n_lam, address(angles), len(angles), code, address(n0), address(ns),
           address(table), address(thick), len(thick), address(omegas), _stack.optional_address(sines),
           *map(address, outs))
    values = outs[0]

    def side(index):
        quantities = {key: values[:, index, q].copy() for q, key in enumerate(_QUANTITIES)}
        if with_derivatives:
            quantities.update({key: outs[1][:, index, q].copy() for q, key in enumerate(_DERIVATIVES)})
        return quantities

    return {"r": side(0), "t": side(1)}


def phase_spectrum(stack, wavelengths, *, pol=None, angle=None, sine=None):
    """
    Phase, GD, GDD and TOD over a wavelength grid. Takes the arguments of
    rta_spectrum, with pol as in phase(), each index as a number or one jet
    per wavelength, and sine, if given, as one jet per wavelength. Returns
    {"r", "t"}, each {"phase_rad", "gd", "gdd", "tod", "magnitude_squared"} as
    arrays over the grid, NaN where the coefficient is exactly zero.
    """
    return _phase_grid(stack, wavelengths, (angle, sine, pol), with_derivatives=False)


def phase_jacobian_spectrum(stack, wavelengths, *, pol=None, angle=None, sine=None):
    """
    The phase grid of phase_spectrum with the thickness derivatives of
    phase_jacobian, each derivative a (nLam, N) array.
    """
    return _phase_grid(stack, wavelengths, (angle, sine, pol), with_derivatives=True)
