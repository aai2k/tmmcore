"""Coherent ellipsometry from reflection amplitudes and thickness differences."""

import unittest

import numpy as np

import tmmcore


STACK = {"incident": 1.0, "substrate": 1.52,
         "layers": [{"n": 2.1 + 0.06j, "d": 71.0}, {"n": 1.46, "d": 105.0}]}


def shifted(stack, i, step):
    layers = stack["layers"].copy()
    layers[i] = dict(layers[i], d=layers[i]["d"] + step)
    return tmmcore.ellipsometry(dict(stack, layers=layers), 550, angle=63)


def difference(a, b, step):
    psi = a["psi_deg"] - b["psi_deg"]
    delta = (a["delta_deg"] - b["delta_deg"] + 180) % 360 - 180
    return np.array([psi, delta]) / step


class Ellipsometry(unittest.TestCase):
    def test_reflection_ratio(self):
        # Macleod, Thin-Film Optical Filters, 5th ed., Eq. 14.17 (p. 554)
        # and Eq. 16.2 (p. 609). Reverse the tangential p axis on reflection.
        rs, rp = [tmmcore.coefficients(STACK, 550, angle=63, pol=side)["reflection"] for side in ("s", "p")]
        rho = -rp / rs
        result = tmmcore.ellipsometry(STACK, 550, angle=63)
        self.assertEqual(set(result), {"psi_deg", "delta_deg"})
        self.assertAlmostEqual(result["psi_deg"], np.degrees(np.arctan(abs(rho))), places=11)
        self.assertAlmostEqual(result["delta_deg"], np.angle(rho, deg=True) % 360, places=11)
        normal = tmmcore.ellipsometry(STACK, 550)
        self.assertAlmostEqual(normal["psi_deg"], 45)
        self.assertAlmostEqual(normal["delta_deg"], 180)

    def test_thickness_derivatives_and_delta_sign(self):
        result = tmmcore.ellipsometry_jacobian(STACK, 550, angle=63)
        self.assertEqual(result["N"], 2)
        for key in ("d_psi_dd", "d_delta_dd"):
            self.assertEqual(result[key].shape, (2,))
        h = 1e-4
        for i in range(result["N"]):
            expected = difference(shifted(STACK, i, h), shifted(STACK, i, -h), 2 * h)
            actual = [result["d_psi_dd"][i], result["d_delta_dd"][i]]
            np.testing.assert_allclose(actual, expected, atol=1e-8)
        azzam = tmmcore.ellipsometry_jacobian(STACK, 550, angle=63, delta_convention="azzam")
        self.assertAlmostEqual(azzam["psi_deg"], result["psi_deg"])
        self.assertAlmostEqual(azzam["delta_deg"], -result["delta_deg"] % 360)
        np.testing.assert_allclose(azzam["d_psi_dd"], result["d_psi_dd"])
        np.testing.assert_allclose(azzam["d_delta_dd"], -result["d_delta_dd"])

    def test_zero_thickness_and_omitted_layers(self):
        layers = [{"n": 2.2, "d": d} for d in (0, -1, np.nan)] + STACK["layers"]
        stack = dict(STACK, layers=layers)
        result = tmmcore.ellipsometry_jacobian(stack, 550, angle=63)
        self.assertEqual(result["N"], 5)
        h = 1e-5
        expected = difference(shifted(stack, 0, h), tmmcore.ellipsometry(STACK, 550, angle=63), h)
        actual = [result["d_psi_dd"][0], result["d_delta_dd"][0]]
        np.testing.assert_allclose(actual, expected, atol=1e-6, rtol=1e-5)
        for key in ("d_psi_dd", "d_delta_dd"):
            np.testing.assert_array_equal(result[key][1:3], [0, 0])

    def test_sampled_indices_and_angles(self):
        wavelengths = [420, 510, 610]
        angles = [37, 44, 71]
        indices = [2.4 + 0.1j, 2.3 + 0.2j, 2.2 + 0.3j]

        def coating(n):
            return dict(STACK, layers=[dict(STACK["layers"][0], n=n), STACK["layers"][1]])

        for convention in ("reversed", "azzam"):
            opts = dict(angle=angles, delta_convention=convention)
            values = tmmcore.ellipsometry_spectrum(coating(indices), wavelengths, **opts)
            grid = tmmcore.ellipsometry_jacobian_spectrum(coating(indices), wavelengths, **opts)
            self.assertEqual(grid["N"], 2)
            for key in ("d_psi_dd", "d_delta_dd"):
                self.assertEqual(grid[key].shape, (3, 2))
            for key in ("psi_deg", "delta_deg"):
                self.assertEqual(values[key].shape, (3,))
                np.testing.assert_allclose(values[key], grid[key], atol=1e-11)
            for i, lam in enumerate(wavelengths):
                point = tmmcore.ellipsometry_jacobian(coating(indices[i]), lam, angle=angles[i],
                                                      delta_convention=convention)
                for key in ("psi_deg", "delta_deg", "d_psi_dd", "d_delta_dd"):
                    np.testing.assert_allclose(grid[key][i], point[key], atol=1e-11)

    def test_vanishing_reflections(self):
        matched = {"incident": 1.0, "substrate": 1.0, "layers": [{"n": 1.0, "d": 0.0}]}
        result = tmmcore.ellipsometry_jacobian(matched, 550)
        for key in ("psi_deg", "delta_deg", "d_psi_dd", "d_delta_dd"):
            self.assertTrue(np.all(np.isnan(result[key])), key)

    def test_homogeneous_medium_at_oblique_incidence(self):
        stack = {"incident": 1.5, "substrate": 1.5, "layers": [{"n": 1.5, "d": 40}, {"n": 2, "d": 0}]}
        grid = tmmcore.ellipsometry_jacobian_spectrum(stack, [500, 550], angle=[45, 70])
        for key in ("psi_deg", "delta_deg", "d_psi_dd", "d_delta_dd"):
            self.assertTrue(np.all(np.isnan(grid[key])), key)

    def test_empty_axes(self):
        for stack, wavelengths in ((STACK, []), (dict(STACK, layers=[]), [550, 630])):
            grid = tmmcore.ellipsometry_jacobian_spectrum(stack, wavelengths)
            self.assertEqual(grid["N"], len(stack["layers"]))
            self.assertEqual(grid["psi_deg"].shape, (len(wavelengths),))
            for key in ("d_psi_dd", "d_delta_dd"):
                self.assertEqual(grid[key].shape, (len(wavelengths), grid["N"]))

    def test_invalid_options_and_stacks(self):
        mixed = dict(STACK, layers=[dict(STACK["layers"][0], incoherent=True)])
        for call, lam in ((tmmcore.ellipsometry, 550), (tmmcore.ellipsometry_jacobian, 550),
                          (tmmcore.ellipsometry_spectrum, [550]), (tmmcore.ellipsometry_jacobian_spectrum, [550])):
            for invalid in ("unknown", 1, None):
                with self.assertRaisesRegex(TypeError, "delta_convention"):
                    call(STACK, lam, delta_convention=invalid)
            with self.assertRaisesRegex(TypeError, "pol"):
                call(STACK, lam, pol="s")
            with self.assertRaisesRegex(TypeError, "incoherent"):
                call(mixed, lam)
        with self.assertRaisesRegex(TypeError, "angle"):
            tmmcore.ellipsometry_spectrum(STACK, [550, 630], angle=[47])
        with self.assertRaisesRegex(TypeError, "layer 0"):
            tmmcore.ellipsometry_jacobian_spectrum(dict(STACK, layers=[{"n": [2.1], "d": 40}]), [550, 630])
