"""Coherent point results against the fixtures and tolerances used by the Rust crate."""

import json
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

import tmmcore
from tmmcore._library import lib

DATA = Path(__file__).resolve().parents[2] / "rust" / "tests" / "data"
STACK = {"incident": 1.0, "substrate": 1.52, "layers": [{"n": 2.1, "d": 50}, {"n": 1.4, "d": 100}]}


def cases(name):
    rows = json.loads((DATA / name).read_text(encoding="utf-8"))["cases"]
    if not rows:
        raise ValueError(f"{name} has no cases")
    for row in rows:
        stack = {
            "incident": complex(*row["incident"]),
            "substrate": complex(*row["substrate"]),
            "layers": [{"n": complex(*layer["index"]),
                        "d": np.nan if layer["thickness_nm"] is None else layer["thickness_nm"]}
                       for layer in row["layers"]],
        }
        yield row, dict(stack=stack, wavelength=row["wavelength_nm"], angle=row["angle_deg"], pol=row["polarization"])


class Optics(unittest.TestCase):
    def test_coefficients(self):
        for case, args in cases("tmmcore.json"):
            with self.subTest(case=case["name"]):
                result = tmmcore.coefficients(**args)
                self.assertEqual(result["rta"], tmmcore.rta(**args))
                for key, source in (("R", "reflectance"), ("A", "absorptance")):
                    self.assertAlmostEqual(result["rta"][key], case[source], delta=1e-13)
                np.testing.assert_allclose(result["rta"]["T"], case["transmittance"], rtol=1e-12, atol=0)
                self.assertAlmostEqual(result["transmission_log_scale"], case["t_log_scale"], delta=1e-12)
                # The fixture records only powers at some exact critical angles.
                if case["r"] is not None:
                    self.assertAlmostEqual(result["reflection"], complex(*case["r"]), delta=1e-13)
                if case["t"] is not None:
                    np.testing.assert_allclose(result["transmission"], complex(*case["t"]), rtol=1e-12, atol=0)
                np.testing.assert_allclose(result["incident_admittance"], complex(*case["incident_admittance"]),
                                           rtol=1e-14, atol=0)

    def test_interface_admittances(self):
        for case, args in cases("admittance.json"):
            with self.subTest(case=case["name"]):
                result = tmmcore.interface_admittances(**args)
                self.assertEqual(len(result["layers"]), len(case["y"]) - 1)
                self.assertEqual(result["interfaces"].dtype, np.complex128)
                actual = [result["incident"], result["substrate"], *result["interfaces"]]
                expected = [complex(*pair) for pair in [case["eta0"], case["eta_s"], *case["y"]]]
                np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=0)

    def test_field_profile(self):
        for case, args in cases("field.json"):
            with self.subTest(case=case["name"]):
                result = tmmcore.field_profile(**args, points_per_layer=case["points_per_layer"])
                self.assertEqual(result["layer_count"], case["layer_count"])
                for key in ("z_nm", "e2", "e2_tangential", "e2_normal", "layer_bounds_nm"):
                    self.assertEqual(result[key].dtype, np.float64)
                    np.testing.assert_allclose(result[key], case[key], rtol=1e-11, atol=1e-300, err_msg=key)

    def test_active_layers(self):
        skipped = [{"n": 3.0, "d": d} for d in (0, -1, np.nan)]
        front, back = STACK["layers"]
        stack = {**STACK, "layers": [front, *skipped, back]}
        result = tmmcore.interface_admittances(stack, 550)
        for entry, layer in zip(result["layers"], STACK["layers"]):
            alone = tmmcore.interface_admittances({**STACK, "layers": [layer]}, 550)
            self.assertEqual(set(entry), {"admittance", "phase"})
            self.assertEqual(entry, alone["layers"][0])
            self.assertEqual(entry["admittance"], layer["n"])
        self.assertEqual(len(result["interfaces"]), 3)
        self.assertEqual(len(tmmcore.field_profile(stack, 550)["z_nm"]), 201)
        for points in (0, 1, np.int32(2)):
            field = tmmcore.field_profile(stack, 550, points_per_layer=points)
            np.testing.assert_array_equal(field["z_nm"], [0, 25, 50, 100, 150])
            np.testing.assert_array_equal(field["layer_bounds_nm"], [0, 50, 150])

    def test_point_arguments(self):
        for call in (tmmcore.coefficients, tmmcore.interface_admittances, tmmcore.field_profile):
            with self.subTest(call=call.__name__):
                np.testing.assert_equal(call(STACK, 550), call(STACK, 550, pol="s"))
                for kwargs in ({"angle": 45}, {"pol": "avg"}, {"sine": tmmcore.jet_constant(0)}):
                    with self.assertRaises(TypeError):
                        call(STACK, 550, **kwargs)
                with self.assertRaisesRegex(TypeError, "incoherent"):
                    call({**STACK, "layers": [{"n": 1.52, "d": 1e6, "incoherent": True}]}, 550)
                for wavelength in (0, -1, np.nan, np.inf):
                    with self.assertRaisesRegex(ValueError, "wavelength"):
                        call(STACK, wavelength)
                with self.assertRaisesRegex(ValueError, "angle"):
                    call(STACK, 550, angle=np.inf, pol="s")
                with self.assertRaisesRegex(ValueError, "indices"):
                    call({**STACK, "substrate": np.nan}, 550)
                with self.assertRaisesRegex(ValueError, "thickness"):
                    call({**STACK, "layers": [{"n": 1.52, "d": np.inf}]}, 550)

    def test_sample_count(self):
        for bad in (True, 1.5, "2", [1], None):
            with self.assertRaisesRegex(TypeError, "points_per_layer"):
                tmmcore.field_profile(STACK, 550, points_per_layer=bad)
        with self.assertRaisesRegex(ValueError, "points_per_layer"):
            tmmcore.field_profile(STACK, 550, points_per_layer=-1)
        with self.assertRaisesRegex(OverflowError, "points_per_layer"):
            tmmcore.field_profile(STACK, 550, points_per_layer=2 ** 64)
        with self.assertRaisesRegex(OverflowError, "buffer"):
            tmmcore.field_profile(STACK, 550, points_per_layer=np.iinfo(np.intc).max)

    def test_layer_buffer_size(self):
        class Oversized(list):
            def __len__(self):
                return np.iinfo(np.intc).max // 3 + 1

        with self.assertRaisesRegex(OverflowError, "buffer"):
            tmmcore.interface_admittances({**STACK, "layers": Oversized()}, 550)

    def test_kernel_failure(self):
        for call in (tmmcore.interface_admittances, tmmcore.field_profile):
            for count in (-1, 3):
                with mock.patch.object(lib, "tmm_" + call.__name__, return_value=count):
                    with self.assertRaises(RuntimeError):
                        call(STACK, 550)
