# tmmcore

**Fast transfer-matrix calculations for thin-film optics in Python.**

[Documentation](https://aai2k.github.io/tmmcore/) · [Python](https://aai2k.github.io/tmmcore/python/) · [Source](https://github.com/aai2k/tmmcore)

Pass a wavelength array to `rta_spectrum` to calculate reflectance, transmittance and absorptance for both polarizations in one call. For long spectra, use `threads` to split the work across CPU cores. When fitting layer thicknesses, `prepare_rta_spectrum` lets you reuse the same materials and wavelength grid across trials.

The wheel includes the C kernel and requires only NumPy. tmmcore also computes reflection Ψ and Δ, phase dispersion and exact analytic thickness derivatives. The same calculations are available in [JavaScript and WebAssembly](https://aai2k.github.io/tmmcore/getting-started/), [C](https://aai2k.github.io/tmmcore/c/) and [Rust](https://aai2k.github.io/tmmcore/rust/).

## Install

```bash
pip install tmmcore
```

Wheels are built for Windows (x86-64), macOS (Intel and Apple silicon) and Linux (x86-64 and ARM64, glibc), for Python 3.9 and later.

## Use

```python
import tmmcore

# A quarter-wave MgF2 layer on glass, at 550 nm, normal incidence.
stack = {"incident": 1.0, "substrate": 1.52,
         "layers": [{"n": 1.38, "d": 550 / (4 * 1.38)}]}   # d in nm

print(tmmcore.rta(stack, 550)["R"])   # 0.012600790214630274
```

Layers run from the incident medium toward the substrate. In `rta_spectrum` any n or k can be one value per wavelength. A quarter-half-quarter antireflection coating on BK7-like glass (Macleod, *Thin-Film Optical Filters* 5th ed., ch. 4), with Cauchy indices:

```python
import numpy as np
import tmmcore

def cauchy(a, b):
    return lambda lam: a + b / lam**2

low, high, mid, glass = cauchy(1.377, 2000), cauchy(2.170, 8000), cauchy(1.680, 5000), cauchy(1.504, 4200)
lam = np.arange(400.0, 701.0, 2.0)   # nm

# Quarter, half and quarter wave at 510 nm, the layer facing air first.
layers = [
    {"n": low(lam), "d": 0.25 * 510 / low(510)},
    {"n": high(lam), "d": 0.5 * 510 / high(510)},
    {"n": mid(lam), "d": 0.25 * 510 / mid(510)},
]
coated = tmmcore.rta_spectrum({"incident": 1.0, "substrate": {"n": glass(lam)}, "layers": layers}, lam)

print(f"{coated['R'].mean():.2%}")   # 0.25%, against 4.25% for bare glass
```

Eight example programs, from one quarter-wave layer to an optimized coating and what thickness errors do to it, are in [python/examples](https://github.com/aai2k/tmmcore/tree/main/python/examples); the [documentation](https://aai2k.github.io/tmmcore/python-examples/01_quarter_wave/) shows them with their output.

For glass coated on both faces, put the glass between the coatings as a layer with `"incoherent": True`. Set `substrate` to the medium after the back coating. The [mixed stack examples](https://aai2k.github.io/tmmcore/api/#incoherent-layers) show how to specify the same layers with a separate mask.

## Calls

| Call | Returns |
|---|---|
| `rta`, `rta_spectrum` | R, T and A |
| `rta_spectrum_polarized` | R, T and A over a coherent band in just one polarization, `pol="s"` or `pol="p"` |
| `rta_mixed`, `rta_spectrum_mixed` | R, T and A with one coherence flag per layer |
| `prepare_rta_spectrum`, `prepare_rta_spectrum_mixed` | A reusable spectrum for trying different thicknesses |
| `ellipsometry`, `ellipsometry_spectrum` | Reflection Ψ and Δ in degrees |
| `ellipsometry_jacobian`, `ellipsometry_jacobian_spectrum` | Both angles and their thickness derivatives in degrees per nm |
| `jacobian`, `jacobian_spectrum` | R, T and A, and their derivatives in each layer's thickness |
| `hessian`, `hessian_spectrum` | the same, and the second derivatives |
| `needle_scan`, `needle_scan_spectrum` | the derivatives of R, T and A for inserting a thin layer anywhere in the stack |
| `phase`, `phase_spectrum` | phase, GD, GDD and TOD of r and t |
| `phase_jacobian`, `phase_jacobian_spectrum` | the same, and their thickness derivatives |
| `monitor_curve`, `deposition_spectra`, `growing_stack` | R and T in s and p while the layers are deposited |
| `coefficients`, `interface_admittances`, `field_profile` | complex amplitudes and powers, interface admittances and electric field intensity through the coating |
| `coefficient_jets`, `coefficient_thickness_jets` | complex amplitude jets and their thickness derivatives |
| `coefficient_phase_dispersion`, `coefficient_phase_thickness_derivatives` | phase quantities and their thickness derivatives from one coefficient |
| `jet_*`, `wavelength_omega_jet`, `omega_from_lambda_nm` | Taylor-jet arithmetic, which builds the dispersive indices the phase calls take |

Pass the whole wavelength array to `rta_spectrum` in one call. It returns both polarizations and their mean by default. For a coherent band in one polarization, use `tmmcore.rta_spectrum_polarized(stack, wavelengths, angle=45, pol="s")`. Results are dictionaries of numbers or NumPy arrays.

Angles are in degrees from the normal. The [API reference](https://aai2k.github.io/tmmcore/api/) covers polarization, sampled indices, derivatives and phase.

## Conventions

| | |
|---|---|
| Refractive index | ñ = n + ik, with **k ≥ 0** for absorbing media; n may instead be complex, n + ik |
| Time factor | exp(−iωt), so a wave exp(i(kz − ωt)) decays for k > 0 |
| p-polarized amplitudes | from the tilted admittance n/cos θ, so r_p = r_s at normal incidence |
| Wavelength, thickness | nanometres |
| Angle of incidence | degrees from normal |
| Phase | radians, in Macleod's sign convention; GD, GDD and TOD in fs, fs² and fs³ |
| Layer order | incident medium first, substrate last |

## Licence

[MIT](https://github.com/aai2k/tmmcore/blob/main/LICENSE) © Andrey Achapovsky
