"""Mixed coherent and incoherent stacks against Byrnes' inc_tmm and the point and grid kernels."""

import json
import math
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

import tmmcore
from tmmcore._library import lib

FIXTURE = Path(__file__).resolve().parents[2] / "rust" / "tests" / "data" / "incoherent.json"
FRONT = {"n": 2.12, "d": 72}
BACK = {"n": 1.38, "d": 98}


def plate(**slab):
    glass = {"n": 1.52, "d": 1e6, "incoherent": True, **slab}
    return {"incident": 1, "substrate": 1, "layers": [FRONT, glass, BACK]}


def separate_mask(stack):
    layers = [layer.copy() for layer in stack["layers"]]
    return {**stack, "layers": layers}, [layer.pop("incoherent", False) for layer in layers]


class Incoherent(unittest.TestCase):
    def test_against_inc_tmm(self):
        cases = json.loads(FIXTURE.read_text(encoding="utf-8"))
        self.assertTrue(cases)
        for case in cases:
            with self.subTest(case=case["name"]):
                stack, wavelength = case["stack"], case["wavelength"]
                options = {"angle": case["angle"], "pol": case["pol"]}
                point = tmmcore.rta(stack, wavelength, **options)
                grid = tmmcore.rta_spectrum(stack, [wavelength], **options)
                bare, mask = separate_mask(stack)
                self.assertEqual(tmmcore.rta_mixed(bare, mask, wavelength, **options), point)
                np.testing.assert_equal(tmmcore.rta_spectrum_mixed(bare, mask, [wavelength], **options), grid)
                for key in ("R", "T"):
                    self.assertAlmostEqual(point[key], case[key], delta=1e-12)
                    self.assertAlmostEqual(grid[key][0], case[key], delta=1e-12)
                    self.assertEqual(grid[key][0], grid[key + case["pol"]][0])
                self.assertAlmostEqual(sum(point.values()), 1, delta=1e-12)
                self.assertAlmostEqual(point["A"], grid["A"][0], delta=1e-12)

    def test_absorption_outside_lossless_mirrors(self):
        mirror = [{"n": n, "d": 550 / (4 * n)} for n in (2.35, 1.45)] * 50
        layers = mirror + [{"n": 1.5, "d": 1e6, "incoherent": True}] + mirror[::-1]
        # Macleod Eq. 2.165 evaluated with 90-digit film matrices at 560 nm.
        for incident, substrate, target in [(1, 1 + 0.01j, 1.9694744643830567e-21),
                                            (1 + 0.01j, 1, 1.969671411829495e-21)]:
            stack = {"incident": {"n": incident}, "substrate": {"n": substrate}, "layers": layers}
            result = tmmcore.rta_spectrum(stack, [560])
            self.assertAlmostEqual(result["T"][0] / target, 1, delta=1e-13)

        exit_medium = {"n": 1.0, "k": 1e-5}
        part = {"incident": 1, "substrate": exit_medium, "layers": layers}
        before = tmmcore.rta(part, 560)["T"]
        extended = layers + [{**exit_medium, "d": 1e6, "incoherent": True}]
        after = tmmcore.rta({**part, "layers": extended}, 560)["T"]
        self.assertAlmostEqual(after / before, np.exp(-4 * np.pi * 1e-5 * 1e6 / 560), delta=1e-13)
        self.assertAlmostEqual(after / 1.5731108528057965e-21, 1, delta=1e-13)

        film = {"n": 1.0, "k": 0.1}
        coated = {**part, "substrate": film, "layers": layers + [{**film, "d": 100}]}
        self.assertAlmostEqual(tmmcore.rta(coated, 560)["T"] / 1.57803370922314e-21, 1, delta=1e-13)

    def test_critical_angle(self):
        for angle in (60, 89):
            gap = {"n": 1.5 * math.sin(math.radians(angle)), "d": 1e6, "incoherent": True}
            part = {"incident": 1.5, "substrate": 1.5, "layers": [gap]}
            for pol in ("s", "p"):
                self.assertEqual(tmmcore.rta(part, 550, angle=angle, pol=pol)["T"], 0)
                self.assertGreater(tmmcore.rta(part, 550, angle=angle - 1e-6, pol=pol)["T"], 0)

    def test_gain_behind_a_clear_spacer(self):
        clear = {"n": 1.5, "d": 1e6, "incoherent": True}
        active = {**clear, "k": -2e-5}
        rear = tmmcore.rta({"incident": 1.5, "substrate": 1, "layers": [active]}, 550)
        expected = 0.96 * rear["T"] / (1 - 0.04 * rear["R"])
        both = tmmcore.rta({"incident": 1, "substrate": 1, "layers": [clear, active]}, 550)
        self.assertAlmostEqual(both["T"], expected, delta=1e-13)

    def test_dispersive_plate(self):
        wavelengths, angles = [450, 550, 630, 700, 800], [0, 45, 65, 20, 55]
        indices = np.array([1.54 + 1e-5j, 1.52 + 2e-5j, 1.51 + 4e-5j, 1.50 + 0j, 1.49 + 3e-5j])
        grid = tmmcore.rta_spectrum(plate(n=indices), wavelengths, angle=angles)
        stack, mask = separate_mask(plate(n=indices))
        flags = np.repeat(mask, 2)[::2]
        np.testing.assert_equal(tmmcore.rta_spectrum_mixed(stack, flags, wavelengths, angle=angles), grid)
        for i, (wavelength, angle, n) in enumerate(zip(wavelengths, angles, indices)):
            for pol in ("s", "p", "avg"):
                point = tmmcore.rta(plate(n=n), wavelength, angle=angle, pol=pol)
                for key, value in point.items():
                    self.assertEqual(value, grid[key if pol == "avg" else key + pol][i])
            for key in ("R", "T", "A"):
                self.assertEqual(grid[key][i], (grid[key + "s"][i] + grid[key + "p"][i]) / 2)

    def test_coherent_path(self):
        unmarked, _ = separate_mask(plate())
        absent = {**unmarked, "layers": [FRONT, BACK]}
        with mock.patch.object(lib, "tmm_rta_mixed") as mixed, mock.patch.object(lib, "tmm_rta_spectrum_mixed") as grid:
            for call, wavelengths in ((tmmcore.rta, 550), (tmmcore.rta_spectrum, [450, 550])):
                np.testing.assert_equal(call(plate(incoherent=False), wavelengths), call(unmarked, wavelengths))
                for d in (0, -1, np.nan):
                    np.testing.assert_equal(call(plate(d=d), wavelengths), call(absent, wavelengths))
            self.assertEqual(tmmcore.rta_mixed(unmarked, (False,) * 3, 550), tmmcore.rta(unmarked, 550))
            empty = {**unmarked, "layers": []}
            np.testing.assert_equal(tmmcore.rta_spectrum_mixed(empty, [], [550]), tmmcore.rta_spectrum(empty, [550]))
            mixed.assert_not_called()
            grid.assert_not_called()

    def test_absent_layer_alongside_a_slab(self):
        for d in (0, -1, np.nan):
            stack = plate(incoherent=np.bool_(True))
            stack["layers"].insert(1, {"n": 2.4, "d": d, "incoherent": True})
            separate, mask = separate_mask(stack)
            self.assertEqual(tmmcore.rta(stack, 550), tmmcore.rta(plate(), 550))
            np.testing.assert_equal(tmmcore.rta_spectrum_mixed(separate, mask, [450, 550]),
                                    tmmcore.rta_spectrum(plate(), [450, 550]))

    def test_mask_and_buffers_share_a_layer_snapshot(self):
        class MutatingThickness(float):
            def __float__(self):
                layers.pop()
                return super().__float__()

        for call, wavelengths in ((tmmcore.rta, 550), (tmmcore.rta_spectrum, [550])):
            layers = [{"n": 1.5, "incoherent": True, "d": 1e6}, {"n": 2.2, "d": 50}]
            stack = {"incident": 1, "substrate": 1, "layers": layers}
            expected = call(stack, wavelengths)
            layers[1]["d"] = MutatingThickness(50)
            np.testing.assert_equal(call(stack, wavelengths), expected)
            self.assertEqual(len(layers), 1)

    def test_flag_is_boolean(self):
        for call, wavelengths in ((tmmcore.rta, 550), (tmmcore.rta_spectrum, [450, 550])):
            for bad in (None, 0, 1, "true", [True], np.array([False])):
                with self.assertRaisesRegex(TypeError, "layer 1 incoherent must be a boolean"):
                    call(plate(incoherent=bad), wavelengths)
            with self.assertRaisesRegex(TypeError, "substrate has 'incoherent'"):
                call({**plate(), "substrate": {"n": 1, "incoherent": True}}, wavelengths)

    def test_mask(self):
        stack, mask = separate_mask(plate())
        for call, wavelengths in ((tmmcore.rta_mixed, 550), (tmmcore.rta_spectrum_mixed, [550])):
            for bad in (None, True, [], mask[:2], mask * 2, [0, 1, 0], ["s", "p", "s"], [True, None, False],
                        np.array(True), np.array([mask]), np.array(mask, dtype=float),
                        np.ma.array(mask, mask=[False, True, False])):
                with self.assertRaisesRegex(TypeError, "incoherent must be a list of 3 booleans"):
                    call(stack, bad, wavelengths)
            for flag in (True, False):
                with self.assertRaisesRegex(TypeError, "layer 1 has 'incoherent'"):
                    call(plate(incoherent=flag), mask, wavelengths)

    def test_coherent_calls_refuse_the_key(self):
        calls = [
            (tmmcore.jacobian, 550, {}), (tmmcore.jacobian_spectrum, [550], {}),
            (tmmcore.hessian, 550, {}), (tmmcore.hessian_spectrum, [550], {}),
            (tmmcore.needle_scan, 550, {"candidates": [1.46]}),
            (tmmcore.needle_scan_spectrum, [550], {"candidates": [1.46]}),
            (tmmcore.phase, 550, {}), (tmmcore.phase_spectrum, [550], {}),
            (tmmcore.phase_jacobian, 550, {}), (tmmcore.phase_jacobian_spectrum, [550], {}),
            (tmmcore.monitor_curve, 550, {"top": 1.38, "thicknesses": [0]}),
            (tmmcore.deposition_spectra, [550], {}), (tmmcore.growing_stack, [550], {}),
        ]
        for call, wavelengths, options in calls:
            for flag in (True, False):
                with self.subTest(call=call.__name__, flag=flag):
                    with self.assertRaisesRegex(TypeError, "layer 1 has 'incoherent'"):
                        call(plate(incoherent=flag), wavelengths, **options)
