"""
The stack every call takes, read into the arrays the C kernel uses.

A stack is a dict {"incident": ..., "substrate": ..., "layers": [...]}, the
layers ordered from the incident medium toward the substrate, each
{"n": ..., "k": ..., "d": ...} with d in nm. Only rta, rta_spectrum and
prepare_rta_spectrum take the optional boolean "incoherent" on a layer. A medium is a number or
{"n": ..., "k": ...}. Each n and k is a number, or in a Spectrum call one value
per wavelength; k may be left out and is then 0. n may also be complex, n + ik,
with k left out. k ≥ 0 for absorbing media. A key the stack, a layer or a
medium does not take raises, so a misspelled k cannot read as a lossless layer.

The phase calls also take an index as a Taylor jet in ω (jet.py), which
carries the material's dispersion: one jet at one wavelength, one per
wavelength in a Spectrum call, as complex arrays of shape (4,) and (nLam, 4).
A number there is a constant index with no dispersion. Values per wavelength
without derivatives are refused, since group delay computed from them would
leave out the material's dispersion.
"""

import numbers

import numpy as np

NO_DISPERSION = ("has no derivatives, so GD would miss the material's dispersion: give a jet per "
                 "wavelength (see jet_from_derivatives), or one number for a constant index")

_STACK_KEYS = ("incident", "substrate", "layers")
_LAYER_KEYS = ("n", "k", "d")
_LAYER_KEY_SET = frozenset(_LAYER_KEYS)
_MEDIUM_KEYS = ("n", "k")

# The types most values come as, checked by exact type before the `numbers`
# ABCs, which give the same answer for them at several times the cost.
_REALS = frozenset((float, int, np.float64))
_NUMBERS = _REALS | {complex, np.complex128}
# The types of n and k whose ñ _index works out in Python's complex arithmetic:
# a number with k left out, or two real numbers.
_PLAIN_TYPES = frozenset([(t, type(None)) for t in _NUMBERS] + [(t, u) for t in _REALS for u in _REALS])


def address(array):
    """The address of a C-contiguous array, for a pointer argument."""
    return array.ctypes.data


def is_real(value):
    return type(value) in _REALS or (isinstance(value, numbers.Real) and not isinstance(value, bool))


def is_number(value):
    return type(value) in _NUMBERS or (isinstance(value, numbers.Complex) and not isinstance(value, bool))


def as_array(value):
    """value as a numpy array, or None where numpy cannot make one, as from a ragged list."""
    try:
        return np.asarray(value)
    except ValueError:
        return None


def numeric_array(value, shape, complex_allowed=False):
    """value as an array if it has this shape and holds numbers, real ones unless complex_allowed; else None."""
    array = as_array(value)
    if array is None or array.shape != shape or not np.issubdtype(array.dtype, np.number):
        return None
    return array if complex_allowed or not np.iscomplexobj(array) else None


def optional_address(array):
    """The address of an array, or None, a null pointer, for no array."""
    return None if array is None else address(array)


def _check_keys(value, keys, where, what, optional=()):
    """A key that `what`, a stack, a layer or a medium, does not take raises and names the keys it does."""
    allowed = keys + optional
    for key in value:
        if key not in allowed:
            extra = "".join(f", plus optional {name}" for name in optional)
            raise TypeError(f"{where} has '{key}'; {what} takes {', '.join(keys[:-1])} and {keys[-1]}{extra}")


def _read_medium(value, where):
    if is_number(value):
        return value, None
    if isinstance(value, dict) and "n" in value:
        _check_keys(value, _MEDIUM_KEYS, where, "a medium")
        return value["n"], value.get("k")
    raise TypeError(f"{where} must be a number or {{ n, k }}")


def _layer_keys(layer, i):
    if not isinstance(layer, dict) or "n" not in layer or "d" not in layer:
        raise TypeError(f"layer {i} needs {{n, d}}")
    return layer


def _thickness(layer, i, optional):
    """d of layer i in nm, after the layer's other keys."""
    if not layer.keys() <= _LAYER_KEY_SET:  # a set test first, so the layer's name is built only for a message
        _check_keys(layer, _LAYER_KEYS, f"layer {i}", "a layer", optional)
    if not is_real(layer["d"]):
        raise TypeError(f"layer {i} d must be a number (nm)")
    return float(layer["d"])


def stack_layers(stack):
    """A fresh list of layers after checking the stack keys and each layer's required keys."""
    if not isinstance(stack, dict) or not isinstance(stack.get("layers"), (list, tuple)):
        raise TypeError("stack must be { incident, substrate, layers: [{ n, k, d }] }")
    _check_keys(stack, _STACK_KEYS, "stack", "a stack")
    return [_layer_keys(layer, i) for i, layer in enumerate(stack["layers"])]


def _read_stack(stack, optional=()):
    """
    [(where, n, k)] for the incident medium, the substrate and each layer, and
    the thicknesses. Checked in the JavaScript's order, so the same stack gets
    the same message: the stack's keys, every layer's n and d, then each
    layer's other keys and its thickness, then the media.
    """
    layers = stack_layers(stack)
    thick = np.array([_thickness(layer, i, optional) for i, layer in enumerate(layers)], dtype=np.float64)
    indices = [("incident", *_read_medium(stack.get("incident"), "incident")),
               ("substrate", *_read_medium(stack.get("substrate"), "substrate"))]
    indices += [(f"layer {i}", layer["n"], layer.get("k")) for i, layer in enumerate(layers)]
    return indices, thick, layers


def _layer_mask(layers, thick):
    """Keep all flags when thicknesses will be supplied later by evaluate()."""
    mask = None
    for i, layer in enumerate(layers):
        if "incoherent" not in layer:
            continue
        flag = layer["incoherent"]
        if not isinstance(flag, (bool, np.bool_)):
            raise TypeError(f"layer {i} incoherent must be a boolean")
        if flag and (thick is None or thick[i] > 0):
            if mask is None:
                mask = np.zeros(len(layers), dtype=np.float64)
            mask[i] = 1
    return mask


# ── R/T calls: ñ as a complex number ─────────────────────────────────────────

def _values(value, n_lam, where, complex_allowed):
    """A number, or with n_lam one value per wavelength, as complex128."""
    if is_number(value) and (complex_allowed or is_real(value)):
        return np.complex128(value) if n_lam is None else np.full(n_lam, value, dtype=np.complex128)
    values = None if n_lam is None else numeric_array(value, (n_lam,), complex_allowed)
    if values is None:
        raise TypeError(f"{where} must be a number at one wavelength" if n_lam is None
                        else f"{where} must be a number or {n_lam} numbers, one per wavelength; n and k are two lists")
    return values.astype(np.complex128)


def _index(n, k, n_lam, where):
    """ñ = n + ik, one value or one per wavelength."""
    if (type(n), type(k)) not in _PLAIN_TYPES:
        return _numpy_index(n, k, n_lam, where)
    # Python's complex arithmetic gives the bits of _numpy_index without its
    # numpy scalars, which cost more than the kernel's work on a layer.
    index = complex(n) if k is None else complex(n) + 1j * k
    return index if n_lam is None else np.full(n_lam, index, dtype=np.complex128)


def _numpy_index(n, k, n_lam, where):
    """ñ of any n and k through numpy scalars or arrays; a value no call takes raises."""
    index = _values(n, n_lam, f"{where} n", complex_allowed=True)
    if k is None:
        return index
    if np.iscomplexobj(n):
        raise TypeError(f"{where} k goes inside n when n is complex")
    return index + 1j * _values(k, n_lam, f"{where} k", complex_allowed=False).real


def point_stack(stack, *, with_mask=False):
    """
    A stack at one wavelength, as the one-wavelength kernels take it: ñ of the
    two media, and the layers as N rows [n, k, d].
    """
    indices, thick, layers = _read_stack(stack, ("incoherent",) if with_mask else ())
    n0, ns, *layer_indices = [_index(n, k, None, where) for where, n, k in indices]
    index = np.array(layer_indices, dtype=np.complex128)
    result = n0, ns, np.column_stack((index.real, index.imag, thick))
    return (*result, _layer_mask(layers, thick)) if with_mask else result


def _grid_layers(layers, n_lam):
    """Combine sampled n and k across the whole table to avoid NumPy thread handoffs per layer."""
    if all(type(a) is np.ndarray and a.shape == (n_lam,) and a.dtype.kind in "fiu"
           for _, n, k in layers for a in (n, k)):
        table = np.array([n for _, n, _ in layers], dtype=np.complex128)
        table.imag = [k for _, _, k in layers]
        # Avoid a second complex table for 1j * k. Adding k to the zero
        # imaginary part of n turns either signed zero into positive zero.
        if np.isfinite(table).all() and (table.real != 0).all():
            table.imag += 0.0
            return table
        # A zero n can change sign, and an infinite k can make the real
        # part NaN. Keep the same complex arithmetic as _numpy_index.
        return table.real.astype(np.complex128) + 1j * table.imag
    return np.array([_index(n, k, n_lam, where) for where, n, k in layers], dtype=np.complex128)


def grid_stack(stack, n_lam, *, with_mask=False, variable_thickness=False):
    """
    A stack over a wavelength grid, as the grid kernels take it: ñ per
    wavelength for the two media, (N, nLam) for the layers, and the thicknesses.
    With variable_thickness, keep the mask even for initially absent layers.
    """
    indices, thick, layers = _read_stack(stack, ("incoherent",) if with_mask else ())
    n0, ns = [_index(n, k, n_lam, where) for where, n, k in indices[:2]]
    table = _grid_layers(indices[2:], n_lam)
    result = n0, ns, table.reshape(len(thick), n_lam), thick
    return (*result, _layer_mask(layers, None if variable_thickness else thick)) if with_mask else result


def read_index(value, where, n_lam=None):
    """
    An index given as a medium is, a number or {"n", "k"}: ñ, or with n_lam
    one per wavelength. `where` names it in a message.
    """
    return _index(*_read_medium(value, where), n_lam, where)


def read_candidates(candidates, n_lam=None):
    """
    The materials a needle scan tries: a list of indices, each read by
    read_index. ñ of each, or with n_lam an (nCand, nLam) array.
    """
    if isinstance(candidates, np.ndarray) and candidates.ndim == 1:
        candidates = list(candidates)
    if not isinstance(candidates, (list, tuple)):
        raise TypeError("candidates must be a list of indices, each a number or { n, k }")
    indices = [read_index(value, f"candidate {c}", n_lam) for c, value in enumerate(candidates)]
    shape = (len(indices),) if n_lam is None else (len(indices), n_lam)
    return np.array(indices, dtype=np.complex128).reshape(shape)


# ── Phase calls: ñ as a jet ──────────────────────────────────────────────────

def _jet_index(n, k, n_lam, where):
    """One jet, or with n_lam a jet per wavelength, for an index of a phase call."""
    if is_number(n):
        if k is not None and not is_real(k):
            raise TypeError(f"{where} k per wavelength {NO_DISPERSION}")
        jet = np.zeros(4 if n_lam is None else (n_lam, 4), dtype=np.complex128)
        jet[..., 0] = _index(n, k, None, where)
        return jet
    if k is not None:
        raise TypeError(f"{where} k goes inside the jet when n is a jet")
    jets = numeric_array(n, (4,) if n_lam is None else (n_lam, 4), complex_allowed=True)
    if jets is not None:
        return np.ascontiguousarray(jets, dtype=np.complex128)
    if n_lam is not None and numeric_array(n, (n_lam,), complex_allowed=True) is not None:
        raise TypeError(f"{where} n per wavelength {NO_DISPERSION}")
    raise TypeError(f"{where} n must be a number or a jet" if n_lam is None
                    else f"{where} n must be a number or {n_lam} jets, one per wavelength")


def point_jet_stack(stack):
    """A stack at one wavelength for the phase kernels: the jets of the media, (N, 4) for the layers, and d."""
    indices, thick, _ = _read_stack(stack)
    n0, ns, *layers = [_jet_index(n, k, None, where) for where, n, k in indices]
    return n0, ns, np.array(layers, dtype=np.complex128).reshape(len(thick), 4), thick


def grid_jet_stack(stack, n_lam):
    """A stack over a grid for the phase kernels: jets per wavelength, (N, nLam, 4) for the layers."""
    indices, thick, _ = _read_stack(stack)
    n0, ns, *layers = [_jet_index(n, k, n_lam, where) for where, n, k in indices]
    return n0, ns, np.array(layers, dtype=np.complex128).reshape(len(thick), n_lam, 4), thick
