"""
Coherent reflection ellipsometry and analytic layer thickness derivatives.
See Macleod, Thin-Film Optical Filters, 5th ed., Eq. 14.17 (p. 554) and
Eq. 16.2 (p. 609) for the reflection ratio and phase conventions.
"""

import numpy as np

from . import _options, _stack
from ._library import lib
from ._stack import address


def _convention(value):
    if not isinstance(value, str) or value not in ("reversed", "azzam"):
        raise TypeError("delta_convention must be 'reversed' or 'azzam'")
    return int(value == "azzam")


def _result(psi, delta, slopes):
    result = {"psi_deg": psi, "delta_deg": delta}
    if slopes:
        result.update(N=slopes[0].shape[-1], d_psi_dd=slopes[0], d_delta_dd=slopes[1])
    return result


def _point(stack, wavelength, angle, delta_convention, derivatives):
    lam = _options.read_wavelength(wavelength)
    theta = _options.read_angle(angle)
    convention = _convention(delta_convention)
    n0, ns, layers = _stack.point_stack(stack)
    N = len(layers)
    base = np.empty(2)
    slopes = (np.empty(N), np.empty(N)) if derivatives else ()
    kernel = lib.tmm_ellipsometry_jacobian if derivatives else lib.tmm_ellipsometry
    kernel(lam, theta, convention, n0.real, n0.imag, ns.real, ns.imag, address(layers), N,
           *map(address, slopes), address(base))
    return _result(float(base[0]), float(base[1]), slopes)


def _spectrum(stack, wavelengths, angle, delta_convention, derivatives):
    lambdas = _options.read_wavelengths(wavelengths)
    n_lam = len(lambdas)
    angles = _options.read_angle(angle, n_lam)
    convention = _convention(delta_convention)
    n0, ns, table, thick = _stack.grid_stack(stack, n_lam)
    N = len(thick)
    base = np.empty((n_lam, 2))
    slopes = (np.empty((n_lam, N)), np.empty((n_lam, N))) if derivatives else ()
    kernel = lib.tmm_ellipsometry_jacobian_spectrum if derivatives else lib.tmm_ellipsometry_spectrum
    kernel(address(lambdas), n_lam, address(angles), len(angles), convention,
           address(n0), address(ns), address(table), address(thick), N,
           *map(address, slopes), address(base))
    return _result(base[:, 0].copy(), base[:, 1].copy(), slopes)


def ellipsometry(stack, wavelength, *, angle=0.0, delta_convention="reversed"):
    """
    Reflection Ψ and Δ in degrees for a coherent stack at one wavelength in nm.

    Returns "psi_deg" in [0, 90] and "delta_deg" in [0, 360). With tmmcore's
    tangential reflection coefficients, Ψ = atan2(|rp|, |rs|). The default
    "reversed" convention gives Δ = arg(rp) - arg(rs) + 180° modulo 360°.
    Choose "azzam" for the opposite sign of Δ. If either reflection vanishes,
    Δ is NaN. If both vanish, Ψ is also NaN.
    """
    return _point(stack, wavelength, angle, delta_convention, derivatives=False)


def ellipsometry_spectrum(stack, wavelengths, *, angle=0.0, delta_convention="reversed"):
    """
    Return "psi_deg" and "delta_deg" arrays, one value per wavelength.

    Takes the options of ellipsometry. The angle in degrees and the indices
    may each be constant or sampled once per wavelength.
    """
    return _spectrum(stack, wavelengths, angle, delta_convention, derivatives=False)


def ellipsometry_jacobian(stack, wavelength, *, angle=0.0, delta_convention="reversed"):
    """
    Return ellipsometry plus the layer count "N" and two arrays of length N.

    "d_psi_dd" and "d_delta_dd" are derivatives in degrees/nm. The Δ slope
    follows the continuous phase through a wrap. A zero-thickness layer has
    its right-hand derivative. If either reflection vanishes, both derivative
    arrays contain NaNs.
    """
    return _point(stack, wavelength, angle, delta_convention, derivatives=True)


def ellipsometry_jacobian_spectrum(stack, wavelengths, *, angle=0.0, delta_convention="reversed"):
    """
    Return ellipsometry_spectrum plus the layer count "N" and the thickness
    derivatives "d_psi_dd" and "d_delta_dd" as (nLam, N) arrays in degrees/nm.
    """
    return _spectrum(stack, wavelengths, angle, delta_convention, derivatives=True)
