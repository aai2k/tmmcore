"""Reflectance, transmittance and absorptance of a stack, at one wavelength and over a grid."""

import numpy as np

from . import _options, _stack
from ._library import lib
from ._stack import address


def _with_mask(stack, incoherent):
    """Mark the layers from a separate boolean mask without changing the caller's stack."""
    layers = _stack.stack_layers(stack)
    if isinstance(incoherent, np.ndarray):
        valid = (incoherent.shape == (len(layers),) and incoherent.dtype == np.bool_
                 and not np.ma.is_masked(incoherent))
    else:
        valid = (isinstance(incoherent, (list, tuple)) and len(incoherent) == len(layers)
                 and all(isinstance(flag, (bool, np.bool_)) for flag in incoherent))
    if not valid:
        raise TypeError(f"incoherent must be a list of {len(layers)} booleans, one per layer")
    for i, layer in enumerate(layers):
        if "incoherent" in layer:
            raise TypeError(f"layer {i} has 'incoherent'; use either layer flags or a separate mask")
        if incoherent[i]:
            layers[i] = {**layer, "incoherent": True}
    return {**stack, "layers": layers}


def rta(stack, wavelength, *, angle=0.0, pol="avg"):
    """
    R, T and A at one wavelength.

    stack       {"incident", "substrate", "layers": [{"n", "k", "d"}]}, d in nm
    wavelength  in nm
    angle       angle of incidence in degrees from the normal
    pol         "s", "p", or "avg" for the mean of the two

    Set "incoherent": True on a layer to add the passes through it in
    intensity. Layers are coherent by default.

    Returns {"R", "T", "A"}.
    """
    lam = _options.read_wavelength(wavelength)
    theta = _options.read_angle(angle)
    pol = _options.read_rta_pol(pol)
    n0, ns, layers, incoherent = _stack.point_stack(stack, with_mask=True)

    def run(side):
        out = np.empty(3)
        args = (lam, theta, _options.POL_CODE[side], n0.real, n0.imag, ns.real, ns.imag, address(layers), len(layers))
        if incoherent is None:
            lib.tmm_rta(*args, address(out))
        else:
            lib.tmm_rta_mixed(*args, address(incoherent), address(out))
        return {"R": float(out[0]), "T": float(out[1]), "A": float(out[2])}

    return _options.polarized(pol, run)


def rta_mixed(stack, incoherent, wavelength, *, angle=0.0, pol="avg"):
    """
    R, T and A as in rta, with one boolean per layer in a separate list,
    tuple or array. True marks an incoherent layer. Omit the "incoherent"
    key from each layer when using this call.
    """
    return rta(_with_mask(stack, incoherent), wavelength, angle=angle, pol=pol)


def rta_spectrum(stack, wavelengths, *, angle=0.0, pol="avg", threads=1):
    """
    R, T and A over a wavelength grid.

    Takes the arguments of rta, with the wavelengths as a list or array, and
    the angle as one number or one per wavelength. Set threads to a positive
    integer to split the wavelengths among up to that many native threads
    for this call. The default uses only the calling thread.

    Returns {"R", "T", "A"} for the polarization asked and {"Rs", "Ts", "As",
    "Rp", "Tp", "Ap"} for s and p, each an array over the wavelengths.
    """
    threads = _options.read_threads(threads)
    lambdas = _options.read_wavelengths(wavelengths)
    n_lam = len(lambdas)
    angles = _options.read_angle(angle, n_lam)
    pol = _options.read_rta_pol(pol)
    n0, ns, table, thick, incoherent = _stack.grid_stack(stack, n_lam, with_mask=True)
    outs = [np.empty(n_lam) for _ in range(6)]
    grid = (address(lambdas), n_lam, address(angles), len(angles))
    media = (address(n0), address(ns), address(table), address(thick), len(thick))
    if threads > 1:
        # -1 computes both polarizations, including when pol selects just one for R, T and A.
        lib.tmm_rta_spectrum_threaded(*grid, -1, *media, _stack.optional_address(incoherent),
                                      threads, *map(address, outs))
    elif incoherent is None:
        lib.tmm_rta_spectrum(*grid, *media, *map(address, outs))
    else:
        lib.tmm_rta_spectrum_mixed(*grid, *media, address(incoherent), *map(address, outs))
    both = dict(zip(["Rs", "Ts", "As", "Rp", "Tp", "Ap"], outs))

    def pick(quantity):
        s, p = both[quantity + "s"], both[quantity + "p"]
        return _options.mean(s, p) if pol == "avg" else (s if pol == "s" else p).copy()

    return {"R": pick("R"), "T": pick("T"), "A": pick("A"), **both}


def rta_spectrum_mixed(stack, incoherent, wavelengths, *, angle=0.0, pol="avg", threads=1):
    """
    R, T and A as in rta_spectrum, with the separate mask of rta_mixed.
    The same mask applies to every wavelength. As in rta_spectrum, threads
    limits the number of native threads used by this call.
    """
    return rta_spectrum(_with_mask(stack, incoherent), wavelengths, angle=angle, pol=pol, threads=threads)


def rta_spectrum_polarized(stack, wavelengths, *, angle=0.0, pol, threads=1):
    """
    Compute a coherent spectrum for one polarization. Set pol to "s" or "p"
    even at normal incidence. Wavelengths are in nm and angle is in degrees,
    one number or one per wavelength. As in rta_spectrum, threads limits
    the number of native threads used by this call.

    Returns {"R", "T", "A"}, each an array over the wavelengths.
    """
    threads = _options.read_threads(threads)
    lambdas = _options.read_wavelengths(wavelengths)
    n_lam = len(lambdas)
    angles = _options.read_angle(angle, n_lam)
    if not isinstance(pol, str) or pol not in _options.POL_CODE:
        raise TypeError("pol must be 's' or 'p'")
    n0, ns, table, thick = _stack.grid_stack(stack, n_lam)
    outs = [np.empty(n_lam) for _ in range(3)]
    args = (address(lambdas), n_lam, address(angles), len(angles), _options.POL_CODE[pol],
            address(n0), address(ns), address(table), address(thick), len(thick))
    if threads > 1:
        lib.tmm_rta_spectrum_threaded(*args, None, threads, *map(address, outs), None, None, None)
    else:
        lib.tmm_rta_spectrum_polarized(*args, *map(address, outs))
    return dict(zip(["R", "T", "A"], outs))
