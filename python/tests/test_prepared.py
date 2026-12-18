"""One optical grid, many thickness vectors. Every output must match an ordinary spectrum."""

import copy
import gc
import pickle
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Event
from unittest import mock

import numpy as np

import tmmcore
from tmmcore._library import lib


GRID = np.linspace(400, 800, 71)
ANGLES = np.linspace(0, 68, len(GRID))


def coating():
    return {"incident": 1.0, "substrate": {"n": np.linspace(1.54, 1.50, len(GRID))},
            "layers": [{"n": np.linspace(2.4, 2.3, len(GRID)), "k": np.linspace(0, 0.02, len(GRID)), "d": 65},
                       {"n": 1.52, "d": 0}, {"n": 1.45, "d": 92}]}


def at(stack, thicknesses):
    layers = [dict(layer, d=d) for layer, d in zip(stack["layers"], thicknesses)]
    return dict(stack, layers=layers)


class PreparedSpectrum(unittest.TestCase):
    def assert_same(self, actual, expected):
        self.assertEqual(list(actual), list(expected))
        for key, values in expected.items():
            np.testing.assert_array_equal(actual[key].view(np.uint64), values.view(np.uint64), err_msg=key)

    def test_reuse(self):
        stack = coating()
        for angle in (0, 45, ANGLES):
            for pol in ("avg", "s", "p"):
                options = dict(angle=angle, pol=pol)
                with tmmcore.prepare_rta_spectrum(stack, GRID, **options) as band:
                    self.assertIsInstance(band, tmmcore.PreparedRtaSpectrum)
                    for d in ([65, 0, 92], (61, 8, 0), np.arange(6, dtype="f8")[::2], np.arange(3, dtype="f4")):
                        expected = tmmcore.rta_spectrum(at(stack, d), GRID, **options)
                        self.assert_same(band.evaluate(d), expected)
                        self.assert_same(band.evaluate(d, threads=4), expected)

    def test_snapshots_and_independent_outputs(self):
        stack, wavelengths, angles = coating(), GRID.copy(), ANGLES.copy()
        d = np.array([59., 15., 87.])
        expected = tmmcore.rta_spectrum(at(stack, d), GRID, angle=ANGLES, pol="p")
        with tmmcore.prepare_rta_spectrum(stack, wavelengths, angle=angles, pol="p") as band:
            wavelengths[:] = 1
            angles[:] = 0
            stack["substrate"]["n"][:] = 1
            stack["layers"][0]["n"][:] = 1
            stack["layers"][0]["k"][:] = 1
            stack["layers"].clear()
            first = band.evaluate(d)
            first["R"][:] = -1
            np.testing.assert_array_equal(first["Rp"], expected["Rp"])
            second = band.evaluate(d)
            d[:] = 0
            band.evaluate(d)
        self.assert_same(second, expected)
        self.assertTrue(np.all(first["R"] == -1))

    def test_mask_follows_new_thicknesses(self):
        stack, flagged = coating(), coating()
        flags = np.array([False, True, True])
        flagged["layers"][1]["incoherent"] = True
        flagged["layers"][2]["incoherent"] = True
        with tmmcore.prepare_rta_spectrum(flagged, GRID) as inline, \
                tmmcore.prepare_rta_spectrum_mixed(stack, flags, GRID) as separate:
            flags[:] = False
            for d in ([60, 1e6, 0], [60, 0, 1e5], [60, -1, 0], [60, np.nan, 0], [60, 1e6, 1e5]):
                expected = tmmcore.rta_spectrum(at(flagged, d), GRID)
                self.assert_same(inline.evaluate(d, threads=8), expected)
                self.assert_same(separate.evaluate(d), expected)

    def test_empty(self):
        for grid in ([], [550]):
            for layers, d in (([], []), ([{"n": 1.5, "d": 85}], [85])):
                stack = {"incident": 1, "substrate": 1.52, "layers": layers}
                with tmmcore.prepare_rta_spectrum(stack, grid) as band:
                    self.assert_same(band.evaluate(d), tmmcore.rta_spectrum(stack, grid))

    def test_invalid_inputs(self):
        stack = coating()
        with self.assertRaisesRegex(TypeError, "pol"):
            tmmcore.prepare_rta_spectrum(stack, GRID, pol="x")
        with self.assertRaisesRegex(TypeError, "pol"):
            tmmcore.prepare_rta_spectrum(stack, GRID, pol=np.array(["s", "p"]))
        with self.assertRaisesRegex(TypeError, "angle"):
            tmmcore.prepare_rta_spectrum(stack, GRID, angle=[0, 1])
        with self.assertRaisesRegex(TypeError, "incoherent"):
            tmmcore.prepare_rta_spectrum_mixed(stack, [1, 0, 0], GRID)
        with tmmcore.prepare_rta_spectrum(stack, GRID) as band:
            for d in ([], [1, 2], np.zeros(4)):
                with self.assertRaisesRegex(ValueError, "thicknesses"):
                    band.evaluate(d)
            for d in (None, 45, [[1, 2, 3]], [1, True, 3], [1j, 2, 3], ["1", "2", "3"], np.ones(3, dtype=bool),
                      np.ma.array([1, 2, 3], mask=[False, True, False])):
                with self.assertRaisesRegex(TypeError, "thicknesses"):
                    band.evaluate(d)
            with self.assertRaisesRegex(ValueError, "threads"):
                band.evaluate([10, 20, 30], threads=0)
            with self.assertRaisesRegex(TypeError, "threads"):
                band.evaluate([10, 20, 30], threads=True)

    def test_native_failures(self):
        with mock.patch.object(lib, "tmm_prepare_rta_spectrum", return_value=None), self.assertRaises(MemoryError):
            tmmcore.prepare_rta_spectrum(coating(), GRID)
        with tmmcore.prepare_rta_spectrum(coating(), GRID) as band:
            with mock.patch.object(lib, "tmm_prepared_rta_spectrum_evaluate", return_value=0):
                with self.assertRaises(MemoryError):
                    band.evaluate([65, 0, 92])
            self.assert_same(band.evaluate([65, 0, 92]), tmmcore.rta_spectrum(coating(), GRID))

    def test_copies(self):
        with tmmcore.prepare_rta_spectrum(coating(), GRID) as band:
            shallow, deep = copy.copy(band), copy.deepcopy(band)
            with self.assertRaises(TypeError):
                pickle.dumps(band)
        band.close()
        with self.assertRaisesRegex(ValueError, "closed"):
            band.evaluate([65, 0, 92])
        for other in (shallow, deep):
            with other:
                self.assert_same(other.evaluate([65, 0, 92]), tmmcore.rta_spectrum(coating(), GRID))

    def test_concurrent_evaluations(self):
        stack = coating()
        with tmmcore.prepare_rta_spectrum(stack, GRID, angle=ANGLES) as band:
            with ThreadPoolExecutor(4) as pool:
                vectors = [[d, 15, 75] for d in range(40, 56)]
                results = pool.map(lambda d: band.evaluate(d, threads=4), vectors)
                for d, actual in zip(vectors, results):
                    self.assert_same(actual, tmmcore.rta_spectrum(at(stack, d), GRID, angle=ANGLES))

    def test_close_while_running(self):
        ready, resume = Event(), Event()
        native = lib.tmm_prepared_rta_spectrum_evaluate

        def evaluate(*args):
            ready.set()
            self.assertTrue(resume.wait(timeout=10))
            free.assert_not_called()
            return native(*args)

        with mock.patch.object(lib, "tmm_prepared_rta_spectrum_free", wraps=lib.tmm_prepared_rta_spectrum_free) as free:
            band = tmmcore.prepare_rta_spectrum(coating(), GRID)
            with mock.patch.object(lib, "tmm_prepared_rta_spectrum_evaluate", evaluate), ThreadPoolExecutor(1) as pool:
                result = pool.submit(band.evaluate, [65, 0, 92])
                self.assertTrue(ready.wait(timeout=10))
                band.close()
                resume.set()
                self.assert_same(result.result(), tmmcore.rta_spectrum(coating(), GRID))
            gc.collect()
            free.assert_called_once()
