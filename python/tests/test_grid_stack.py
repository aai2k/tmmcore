"""Layer tables and worker results must match the serial, per-layer calculation bit for bit."""

import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import tmmcore
from tmmcore import _stack


class GridStack(unittest.TestCase):
    def assert_spectra(self, stack, wavelengths, angle, at=None):
        both = tmmcore.rta_spectrum(stack, wavelengths, angle=angle)
        angles = np.broadcast_to(angle, len(wavelengths))
        for pol in ("s", "p"):
            single = tmmcore.rta_spectrum_polarized(stack, wavelengths, angle=angle, pol=pol)
            points = [tmmcore.rta(stack if at is None else at(i), lam, angle=angles[i], pol=pol)
                      for i, lam in enumerate(wavelengths)]
            for key in ("R", "T", "A"):
                expected = np.array([point[key] for point in points])
                self.assertTrue(np.all(np.isfinite(expected)), f"nonfinite scalar {key}{pol}")
                for values in (single[key], both[key + pol]):
                    np.testing.assert_array_equal(values.view(np.uint64), expected.view(np.uint64),
                                                  err_msg=f"{key}{pol}, angles {angles}")

    def test_transparent_spectra(self):
        angles = [0, 45, 37, 61, 64, -0.0, -29, 55, 80]
        incident = np.linspace(1.35, 1.32, len(angles))
        substrate = np.linspace(1.54, 1.50, len(angles))
        high = np.linspace(2.4, 2.3, len(angles))

        def coating(i):
            films = [{"n": high[i], "d": 60}, {"n": 1.46, "d": 95}, {"n": high[i], "d": 120}]
            return {"incident": {"n": incident[i]}, "substrate": {"n": substrate[i]}, "layers": films}

        # Cover every remainder for both two- and four-wavelength groups.
        for count in (2, 3, 6, 7, 8, 9):
            wavelengths = np.linspace(400, 800, count)
            for angle in (0, 57, angles[:count]):
                with self.subTest(count=count, angle=angle):
                    self.assert_spectra(coating(slice(count)), wavelengths, angle, at=coating)

    def test_clear_mirror_rescaling(self):
        pair = [{"n": 2, "d": 68.75}, {"n": 1, "d": 137.5}]
        mirror = {"incident": 1, "substrate": 1.5, "layers": pair * 360}
        self.assert_spectra(mirror, [550, 690, 510, 611, 732], 0)

    def test_critical_and_grazing_spectra(self):
        wavelengths = [420, 500, 550, 630, 800]
        angles = [28, 30.000000000000004, 30, 30.00000000000001, 65]
        gap = {"incident": 2, "substrate": 2, "layers": [{"n": 1, "d": 120}]}
        self.assert_spectra(gap, wavelengths, angles)
        coated = {**gap, "substrate": 1, "layers": [{"n": 1.5, "d": 90}]}
        self.assert_spectra(coated, wavelengths, angles)
        air = {**gap, "incident": 1, "substrate": 1.5}
        self.assert_spectra(air, wavelengths, [0, 89.9999999, 60, 90, 45])

    def test_absorbing_spectra(self):
        # Only some wavelengths need the opaque-layer correction and matrix rescaling.
        losses = np.array([0, 1, 0, 0.7, 0.01])

        for incident in (1, 1.5 + 0.01j):
            def thick(i):
                films = [{"n": 2, "k": losses[i], "d": 5000} for _ in range(6)]
                return {"incident": incident, "substrate": 1.52 + 0.02j, "layers": films}

            self.assert_spectra(thick(slice(None)), [420, 500, 550, 630, 800], [0, 20, 40, 61, 79], at=thick)

    def test_sampled_layers(self):
        samples = np.resize([1.5, 0.0, -0.0, -1.5, 1e-310, 1e308], 701)
        layers = [{"n": samples[::-1], "k": samples, "d": 20.0},
                  {"n": np.linspace(1.0, 2.0, 701, dtype=np.float32), "k": np.arange(701), "d": 30.0}]
        stack = {"incident": 1.0, "substrate": 1.52, "layers": layers}
        _, _, table, _ = _stack.grid_stack(stack, 701)
        expected = [_stack.read_index({"n": layer["n"], "k": layer["k"]}, "layer", 701)
                    for layer in layers]
        self.assertTrue(table.flags.c_contiguous)
        self.assertEqual(table.shape, (2, 701))
        self.assertEqual(table.tobytes(), np.array(expected).tobytes())

    def test_sampled_signed_zeros_and_nonfinite(self):
        losses = np.array([0.0, -0.0, -0.1, 0.1])
        indices = np.array([1.5, 1.4, -1.5, 1e-310])
        samples = [(indices, losses), (np.full(4, -0.0), losses),
                   (indices, np.array([np.inf, -np.inf, np.nan, -0.0]))]
        for n, k in samples:
            layer = {"n": n, "k": k, "d": 20.0}
            stack = {"incident": 1.0, "substrate": 1.52, "layers": [layer]}
            with np.errstate(invalid="ignore"):
                _, _, table, _ = _stack.grid_stack(stack, 4)
                expected = _stack.read_index({"n": n, "k": k}, "layer", 4)
            self.assertEqual(table.tobytes(), expected.tobytes())

    def test_invalid_samples(self):
        layer = {"n": np.ones(3), "k": np.zeros(3), "d": 20.0}
        for invalid, message in [({"n": np.ones(3, dtype=complex)}, "k goes inside n"),
                                 ({"n": np.ones((3, 1))}, "n must be a number or 3 numbers"),
                                 ({"k": np.zeros(3, dtype=bool)}, "k must be a number or 3 numbers")]:
            layers = [layer, {**layer, **invalid}]
            with self.assertRaisesRegex(TypeError, "layer 1 " + message):
                _stack.grid_stack({"incident": 1.0, "substrate": 1.52, "layers": layers}, 3)

    def test_parallel_spectra(self):
        for count, points in ((4, 71), (21, 701)):
            grid = np.linspace(400.0, 750.0, points)
            high = {"n": np.linspace(2.4, 2.3, points), "k": np.full(points, 0.01)}
            low = {"n": np.full(points, 1.46), "k": np.zeros(points)}
            layers = ([high, low] * count)[:count]

            def spectrum(offset):
                films = [{**layer, "d": 50.0 + offset + i} for i, layer in enumerate(layers)]
                stack = {"incident": 1.0, "substrate": 1.52, "layers": films}
                result = tmmcore.rta_spectrum(stack, grid, angle=30)
                return {key: values.tobytes() for key, values in result.items()}

            serial = list(map(spectrum, range(16)))
            for workers in (1, 2, 3, 8):
                with self.subTest(points=points, workers=workers), ThreadPoolExecutor(workers) as pool:
                    self.assertEqual(list(pool.map(spectrum, range(16))), serial)
