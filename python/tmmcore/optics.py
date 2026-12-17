"""Coherent amplitudes, interface admittances and electric fields at one wavelength."""

import math
import numbers

import numpy as np

from . import _options, _stack
from ._library import lib
from ._stack import address

_INT_MAX = np.iinfo(np.intc).max
_MAX_DOUBLES = min(_INT_MAX, np.iinfo(np.intp).max // np.dtype(np.float64).itemsize)


def _check_size(doubles):
    """The C kernel limits each buffer to INT_MAX doubles. NumPy indexes bytes with intp."""
    if doubles > _MAX_DOUBLES:
        raise OverflowError("tmmcore: buffer too large for the kernel")


def _point(stack, wavelength, angle, pol):
    lam = _options.read_wavelength(wavelength)
    theta, _, code = _options.read_phase_options(angle, None, pol)
    if not math.isfinite(lam) or lam <= 0:
        raise ValueError("wavelength must be finite and positive (nm)")
    if not math.isfinite(theta):
        raise ValueError("angle must be finite (degrees)")
    raw = stack.get("layers") if isinstance(stack, dict) else None
    if isinstance(raw, (list, tuple)):
        _check_size(3 * len(raw))
    n0, ns, layers = _stack.point_stack(stack)
    if not np.isfinite(n0) or not np.isfinite(ns) or not np.isfinite(layers[:, :2]).all():
        raise ValueError("refractive indices must be finite")
    if np.isposinf(layers[:, 2]).any():
        raise ValueError("layer thickness cannot be positive infinity")
    return (lam, theta, code, n0.real, n0.imag, ns.real, ns.imag), layers


def _check_count(count, active):
    if count < 0:
        raise RuntimeError("tmmcore: kernel rejected the dimensions or polarization")
    if count != active:
        raise RuntimeError("tmmcore: unexpected layer count from the kernel")


def coefficients(stack, wavelength, *, angle=0.0, pol=None):
    """
    Complex reflection and transmission amplitudes for a coherent stack.
    Wavelength is in nm, angle in degrees from the normal. Choose "s" or "p"
    for pol. At normal incidence the default is "s".

    Returns "reflection", "transmission", "transmission_log_scale",
    "incident_admittance" and "rta" with R, T and A. Multiply the returned
    transmission by exp(-transmission_log_scale) to restore the amplitude.
    The power values already include attenuation.
    """
    args, layers = _point(stack, wavelength, angle, pol)
    out = np.empty(10)
    lib.tmm_coefficients(*args, address(layers), len(layers), address(out))
    return {
        "reflection": complex(*out[:2]),
        "transmission": complex(*out[2:4]),
        "transmission_log_scale": float(out[4]),
        "incident_admittance": complex(*out[5:7]),
        "rta": {"R": float(out[7]), "T": float(out[8]), "A": float(out[9])},
    }


def interface_admittances(stack, wavelength, *, angle=0.0, pol=None):
    """
    Optical admittances at the interfaces, with the arguments of coefficients.
    Returns "incident", "substrate", an array "interfaces" from the front
    surface to the substrate and a list "layers" of admittance and phase
    thickness (radians) for each layer of positive thickness.
    """
    args, layers = _point(stack, wavelength, angle, pol)
    active = int(np.count_nonzero(layers[:, 2] > 0))
    _check_size(6 + 6 * active)
    out = np.empty(3 + 3 * active, dtype=np.complex128)
    count = lib.tmm_interface_admittances(*args, address(layers), len(layers), address(out))
    _check_count(count, active)
    return {
        "incident": complex(out[0]),
        "substrate": complex(out[1]),
        "interfaces": out[2:3 + count].copy(),
        "layers": [{"admittance": complex(eta), "phase": complex(phase)}
                   for eta, phase in out[3 + count:].reshape(count, 2)],
    }


def field_profile(stack, wavelength, *, angle=0.0, pol=None, points_per_layer=100):
    """
    Electric field at depth z in nm for unit incident wave amplitude.
    The incident tangential field is 1 for s and cos(theta_0) for p. In an
    absorbing incident medium the incident p ellipse can have e2 != 1.
    Takes the arguments of coefficients and points_per_layer, the number of
    intervals across each layer of positive thickness (at least two).
    Adjacent layers share a boundary sample. A bare substrate has one sample.

    Returns "z_nm", "e2" (squared semi-major axis of the field ellipse),
    "e2_tangential", "e2_normal", "layer_bounds_nm" and "layer_count".
    """
    if isinstance(points_per_layer, bool) or not isinstance(points_per_layer, numbers.Integral):
        raise TypeError("points_per_layer must be an integer")
    points = int(points_per_layer)
    if points < 0:
        raise ValueError("points_per_layer must be nonnegative")
    if points > _INT_MAX:
        raise OverflowError("points_per_layer must fit in a C int")
    args, layers = _point(stack, wavelength, angle, pol)
    active = int(np.count_nonzero(layers[:, 2] > 0))
    samples = 1 + active * max(points, 2)
    size = 4 * samples + active + 1
    _check_size(size)
    out = np.empty(size)
    count = lib.tmm_field_profile(*args, address(layers), len(layers), points, address(out))
    _check_count(count, active)
    z, e2, tangential, normal = out[:4 * samples].reshape(4, samples)
    return {"z_nm": z, "e2": e2, "e2_tangential": tangential, "e2_normal": normal,
            "layer_bounds_nm": out[4 * samples:], "layer_count": count}
