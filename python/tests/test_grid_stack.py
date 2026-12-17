"""Layer tables and worker results must match the serial, per-layer calculation bit for bit."""

import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import tmmcore
from tmmcore import _stack


class GridStack(unittest.TestCase):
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
