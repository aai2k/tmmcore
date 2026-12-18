"""R, T and A over the same wavelength grid for many sets of layer thicknesses."""

from weakref import finalize

import numpy as np

from . import _options, _stack
from ._library import lib
from ._stack import address
from .rta import _with_mask


def prepare_rta_spectrum(stack, wavelengths, *, angle=0.0, pol="avg"):
    """Copy the stack's optical data once. Pass a new thickness in nm per layer to evaluate().

    The stack, wavelengths and options are those of rta_spectrum. The initial
    thicknesses are checked, but each evaluation supplies all the thicknesses.
    """
    return PreparedRtaSpectrum(stack, wavelengths, angle=angle, pol=pol)


def prepare_rta_spectrum_mixed(stack, incoherent, wavelengths, *, angle=0.0, pol="avg"):
    """As prepare_rta_spectrum with a separate boolean mask in incident-first order."""
    return PreparedRtaSpectrum(_with_mask(stack, incoherent), wavelengths, angle=angle, pol=pol)


class _Snapshot:
    """One native allocation shared by copies and any evaluations still in flight."""

    def __init__(self, stack, wavelengths, angle, pol):
        # Stack validation may call user code. Keep the lengths and buffers
        # consistent even if that code changes a supplied NumPy array.
        lambdas = _options.read_wavelengths(wavelengths).copy()
        self.n_lam = len(lambdas)
        if self.n_lam > _options._INT_MAX:
            raise OverflowError("wavelength count must fit in a C int")
        angles = _options.read_angle(angle, self.n_lam).copy()
        if not isinstance(pol, str):
            raise TypeError("pol must be 's', 'p' or 'avg'")
        self.pol = _options.read_rta_pol(pol)
        n0, ns, table, thick, mask = _stack.grid_stack(stack, self.n_lam, with_mask=True, variable_thickness=True)
        self.count = len(thick)
        if self.count > _options._INT_MAX:
            raise OverflowError("layer count must fit in a C int")
        self.ptr = lib.tmm_prepare_rta_spectrum(
            address(lambdas), self.n_lam, address(angles), len(angles),
            address(n0), address(ns), address(table), self.count, _stack.optional_address(mask))
        if not self.ptr:
            raise MemoryError("tmmcore: could not allocate the prepared spectrum")
        finalize(self, lib.tmm_prepared_rta_spectrum_free, self.ptr)

    def __deepcopy__(self, memo):
        return self

    def __reduce__(self):
        raise TypeError("a prepared spectrum cannot be transferred between processes")


def _thickness_vector(values, count):
    if type(values) is np.ndarray and values.dtype == np.float64 and values.shape == (count,):
        if values.flags.c_contiguous and values.flags.aligned:
            return values
        return values.copy()
    if isinstance(values, (list, tuple)) and not all(map(_stack.is_real, values)):
        raise TypeError("thicknesses must be a list of real numbers (nm)")
    array = _stack.as_array(values)
    if array is None or array.ndim != 1 or array.dtype.kind not in "fiu" or np.ma.is_masked(values):
        raise TypeError("thicknesses must be a list of real numbers (nm)")
    if len(array) != count:
        raise ValueError(f"thicknesses must have {count} entries, one per layer")
    return np.require(array, dtype=np.float64, requirements=["C", "A"])


class PreparedRtaSpectrum:
    """The fixed indices, wavelengths, angles and polarization of a prepared spectrum.

    Use a with block or call close() to release the native snapshot. Each
    evaluate() call returns independent arrays that remain valid after close().
    """

    def __init__(self, stack, wavelengths, *, angle=0.0, pol="avg"):
        self._snapshot = _Snapshot(stack, wavelengths, angle, pol)

    def _live(self):
        snapshot = self._snapshot
        if snapshot is None:
            raise ValueError("tmmcore: the prepared spectrum is closed")
        return snapshot

    def evaluate(self, thicknesses, *, threads=1):
        """Return the nine rta_spectrum arrays for the supplied incident-first thicknesses in nm.

        Pass one number per layer. A contiguous float64 NumPy vector avoids
        conversion. As in rta_spectrum, threads limits native workers for this call.
        """
        # Keep a reference while ctypes releases the GIL, even if another thread calls close().
        snapshot = self._live()
        threads = _options.read_threads(threads)
        thick = _thickness_vector(thicknesses, snapshot.count)
        out = np.empty((6, snapshot.n_lam))
        # One contiguous allocation for Rs, Ts, As, Rp, Tp, Ap.
        p, stride = address(out), out.strides[0]
        if not lib.tmm_prepared_rta_spectrum_evaluate(
                snapshot.ptr, address(thick), snapshot.count, threads,
                p, p + stride, p + 2 * stride, p + 3 * stride, p + 4 * stride, p + 5 * stride):
            raise MemoryError("tmmcore: could not allocate working memory for the prepared spectrum")

        if snapshot.pol == "avg":
            selected = _options.mean(out[:3], out[3:])
        else:
            selected = (out[:3] if snapshot.pol == "s" else out[3:]).copy()
        return {"R": selected[0], "T": selected[1], "A": selected[2],
                "Rs": out[0], "Ts": out[1], "As": out[2], "Rp": out[3], "Tp": out[4], "Ap": out[5]}

    def close(self):
        """Stop accepting calls. In-flight evaluations keep their own reference."""
        self._snapshot = None

    def __enter__(self):
        self._live()
        return self

    def __exit__(self, *exc):
        self.close()
