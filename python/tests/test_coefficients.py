"""Coefficient jets against the JavaScript fixture and the phase calls."""

import json
import unittest
from pathlib import Path

import numpy as np

import tmmcore

FIXTURE = Path(__file__).resolve().parents[2] / "rust" / "tests" / "data" / "coefficients.json"
GLASS = {"incident": 1.0, "substrate": 1.52, "layers": []}


def jets(pairs):
    a = np.asarray(pairs, dtype=np.float64)
    return a[..., 0] + 1j * a[..., 1]


def index(entry):
    return {**entry, "n": jets(entry["n"])}


class Coefficients(unittest.TestCase):
    def test_javascript_fixture(self):
        case = json.loads(FIXTURE.read_text(encoding="utf-8"))
        raw = case["stack"]
        stack = {"incident": index(raw["incident"]), "substrate": index(raw["substrate"]),
                 "layers": [index(layer) for layer in raw["layers"]]}
        expected = case["expected"]
        for call in (tmmcore.coefficient_jets, tmmcore.coefficient_thickness_jets):
            result = call(stack, case["wavelength"], angle=case["angle"], pol=case["pol"])
            keys = {"reflection": "reflection", "transmission": "transmission",
                    "incident_eta": "incidentEta", "substrate_eta": "substrateEta"}
            if call is tmmcore.coefficient_thickness_jets:
                keys.update(reflection_thickness="reflectionThickness", transmission_thickness="transmissionThickness")
            self.assertEqual(set(result), set(keys) | {"transmission_log_scale"})
            self.assertAlmostEqual(result["transmission_log_scale"], expected["transmissionLogScale"], delta=1e-12)
            for name, source in keys.items():
                self.assertEqual(result[name].dtype, np.complex128)
                np.testing.assert_allclose(result[name], jets(expected[source]), rtol=1e-10, atol=1e-12, err_msg=name)

    def test_phase_and_jacobian(self):
        stack = {**GLASS, "layers": [{"n": tmmcore.jet_from_derivatives(2.1, 0.02), "d": 79},
                                     {"n": 1.45, "d": 0}, {"n": 0.14 + 3.98j, "d": 21}]}
        sine = tmmcore.jet_from_derivatives(0.5, 0.01)
        for options in ({}, {"angle": 45, "pol": "s"}, {"sine": sine, "pol": "p"}):
            phase = tmmcore.phase(stack, 550, **options)
            jacobian = tmmcore.phase_jacobian(stack, 550, **options)
            base = tmmcore.coefficient_jets(stack, 550, **options)
            full = tmmcore.coefficient_thickness_jets(stack, 550, **options)
            for side, name in (("r", "reflection"), ("t", "transmission")):
                self.assertEqual(tmmcore.coefficient_phase_dispersion(base[name]), phase[side])
                derivative = np.asfortranarray(full[name + "_thickness"])
                self.assertEqual(derivative.shape, (3, 4))
                values = tmmcore.coefficient_phase_thickness_derivatives(full[name], derivative)
                self.assertEqual(list(values), ["phase_deg", "gd", "gdd", "tod", "log_magnitude_squared"])
                for key, array in values.items():
                    np.testing.assert_array_equal(array, jacobian[side]["d_" + key])

    def test_opaque_transmission(self):
        stack = {**GLASS, "layers": [{"n": 0.15 + 3.2j, "d": 3000}]}
        expected = tmmcore.phase(stack, 550)["t"]
        for call in (tmmcore.coefficient_jets, tmmcore.coefficient_thickness_jets):
            result = call(stack, 550)
            scale = result["transmission_log_scale"]
            self.assertGreater(scale, 0)
            corrected = tmmcore.coefficient_phase_dispersion(result["transmission"], log_scale=scale)
            self.assertEqual(corrected, expected)
            unscaled = tmmcore.coefficient_phase_dispersion(result["transmission"])
            self.assertGreater(unscaled["magnitude_squared"], corrected["magnitude_squared"])

    def test_empty_and_zero(self):
        empty = tmmcore.coefficient_thickness_jets(GLASS, 550)
        self.assertEqual(empty["reflection_thickness"].shape, (0, 4))
        self.assertEqual(empty["transmission_thickness"].shape, (0, 4))
        for derivatives in ([], empty["reflection_thickness"]):
            result = tmmcore.coefficient_phase_thickness_derivatives(empty["reflection"], derivatives)
            self.assertTrue(all(values.shape == (0,) for values in result.values()))
        zero = np.zeros(4)
        self.assertIsNone(tmmcore.coefficient_phase_dispersion(zero))
        self.assertIsNone(tmmcore.coefficient_phase_thickness_derivatives(zero, None))
        undefined = tmmcore.coefficient_phase_thickness_derivatives(zero, [zero])
        self.assertTrue(all(np.isnan(values[0]) for values in undefined.values()))

    def test_arguments(self):
        marked = {**GLASS, "layers": [{"n": 1.4, "d": 50000, "incoherent": True}]}
        for call in (tmmcore.coefficient_jets, tmmcore.coefficient_thickness_jets):
            with self.assertRaisesRegex(TypeError, "layer 0 has 'incoherent'"):
                call(marked, 550)
            with self.assertRaisesRegex(TypeError, "pol"):
                call(GLASS, 550, angle=45)
            with self.assertRaisesRegex(TypeError, "angle or sine"):
                call(GLASS, 550, angle=0, sine=np.zeros(4))
        jet = tmmcore.jet_constant(1)
        for bad in (0, [1, 2, 3], [jet], ["a"] * 4):
            with self.assertRaisesRegex(TypeError, "coefficient_jet"):
                tmmcore.coefficient_phase_dispersion(bad)
            with self.assertRaisesRegex(TypeError, "coefficient_jet"):
                tmmcore.coefficient_phase_thickness_derivatives(bad, [jet])
        for bad in ([jet, [1]], jet, np.zeros((2, 3)), np.zeros((2, 2, 4)), [["a"] * 4]):
            with self.assertRaisesRegex(TypeError, "thickness_jets"):
                tmmcore.coefficient_phase_thickness_derivatives(jet, bad)
        for bad in (False, 1j, [0]):
            with self.assertRaisesRegex(TypeError, "log_scale"):
                tmmcore.coefficient_phase_dispersion(jet, bad)
