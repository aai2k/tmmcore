"""Native wavelength workers must reproduce every bit of the serial spectrum."""

import unittest
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from threading import Barrier
from unittest import mock

import numpy as np

import tmmcore
from tmmcore._library import lib


GRID = np.linspace(400, 800, 701)
ANGLES = np.linspace(0, 68, GRID.size)
FILM = {"n": np.linspace(2.4, 2.3, GRID.size), "k": np.linspace(0, 0.015, GRID.size), "d": 65}
CAP = {"n": 1.45, "d": 92}
COATING = {"incident": 1, "substrate": 1.52, "layers": [FILM, CAP] * 10}
GLASS = {"n": 1.52, "k": 1e-6, "d": 1e6}
PLATE = {"incident": 1, "substrate": 1, "layers": [FILM, GLASS, CAP]}
MASK = [False, True, False]


class SpectrumThreads(unittest.TestCase):
    def assert_identical(self, actual, expected):
        self.assertEqual(list(actual), list(expected))
        for key, values in expected.items():
            self.assertTrue(np.isfinite(values).all(), key)
            np.testing.assert_array_equal(actual[key].view(np.uint64), values.view(np.uint64), err_msg=key)

    def test_uneven_grid(self):
        for angle in (0, 45, ANGLES):
            for pol in ("s", "p", "avg"):
                call = partial(tmmcore.rta_spectrum, COATING, GRID, angle=angle, pol=pol)
                self.assert_identical(call(threads=4), call())
                if pol != "avg":
                    single = partial(tmmcore.rta_spectrum_polarized, COATING, GRID, angle=angle, pol=pol)
                    self.assert_identical(single(threads=8), single())

    def test_mixed(self):
        flagged = {**PLATE, "layers": [FILM, {**GLASS, "incoherent": True}, CAP]}
        expected = tmmcore.rta_spectrum(flagged, GRID, angle=ANGLES)
        self.assert_identical(tmmcore.rta_spectrum(flagged, GRID, angle=ANGLES, threads=2), expected)
        actual = tmmcore.rta_spectrum_mixed(PLATE, MASK, GRID, angle=ANGLES, threads=4)
        self.assert_identical(actual, expected)

    def test_short_grids(self):
        for count in (0, 1, 3, 8, 15):
            call = partial(tmmcore.rta_spectrum, {**COATING, "layers": []}, GRID[:count])
            self.assert_identical(call(threads=8), call())

    def test_dispatch(self):
        calls = (partial(tmmcore.rta_spectrum, COATING, GRID),
                 partial(tmmcore.rta_spectrum_polarized, COATING, GRID, pol="p"),
                 partial(tmmcore.rta_spectrum_mixed, PLATE, MASK, GRID))
        for call in calls:
            with mock.patch.object(lib, "tmm_rta_spectrum_threaded", wraps=lib.tmm_rta_spectrum_threaded) as kernel:
                call()
                call(threads=1)
                kernel.assert_not_called()
                call(threads=np.int64(4))
                kernel.assert_called_once()
                self.assertEqual(kernel.call_args.args[11], 4)

    def test_invalid_threads(self):
        cases = [(TypeError, [True, False, np.bool_(True), 2.0, "4", None]),
                 (ValueError, [0, -1]), (OverflowError, [np.iinfo(np.intc).max + 1])]
        for error, counts in cases:
            for count in counts:
                with self.subTest(threads=count), self.assertRaisesRegex(error, "threads"):
                    tmmcore.rta_spectrum(COATING, GRID, threads=count)

    def test_concurrent_calls(self):
        calls = [partial(tmmcore.rta_spectrum, COATING, GRID, angle=45),
                 partial(tmmcore.rta_spectrum_polarized, COATING, GRID, angle=ANGLES, pol="s"),
                 partial(tmmcore.rta_spectrum_mixed, PLATE, MASK, GRID, angle=ANGLES)]
        ready = Barrier(len(calls))

        def run(call, threads):
            ready.wait(timeout=10)
            return call(threads=threads)

        with ThreadPoolExecutor(len(calls)) as pool:
            for actual, call in zip(pool.map(run, calls, (1, 4, 8)), calls):
                self.assert_identical(actual, call())
