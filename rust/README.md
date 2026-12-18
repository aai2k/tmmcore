# tmmcore

**Fast transfer-matrix calculations for thin-film optics in Rust.**

[API reference](https://aai2k.github.io/tmmcore/api/) · [Rust documentation](https://docs.rs/tmmcore) · [Source](https://github.com/aai2k/tmmcore)

Calculate reflectance, transmittance and absorptance for both polarizations across a wavelength grid in one call. On x86-64, `rta_spectrum` uses SIMD for coherent spectra through transparent and absorbing films. For repeated thickness trials, `prepare_rta_spectrum` lets you reuse the materials and grid.

The crate also computes reflection Ψ and Δ, phase dispersion and exact analytic thickness derivatives. The same calculations are available in [JavaScript and WebAssembly](https://aai2k.github.io/tmmcore/getting-started/), [Python](https://aai2k.github.io/tmmcore/python/) and [C](https://aai2k.github.io/tmmcore/c/).

## Install

```sh
cargo add tmmcore
```

The crate requires Rust 1.87 or later.

## A quarter-wave coating

```rust
use tmmcore::{Complex64, Layer, RtaOptions, Stack, TmmError, rta};

fn main() -> Result<(), TmmError> {
    let layers = [Layer {
        index: Complex64::new(1.38, 0.0),
        thickness_nm: 550.0 / (4.0 * 1.38),
    }];
    let stack = Stack {
        incident: Complex64::new(1.0, 0.0),
        substrate: Complex64::new(1.52, 0.0),
        layers: &layers,
    };
    let result = rta(&stack, 550.0, RtaOptions::default())?;
    println!("{}", result.reflectance); // 0.012600790214630274
    Ok(())
}
```

The [Rust examples](https://aai2k.github.io/tmmcore/rust-examples/) include a wavelength grid and a glass plate coated on both faces. Run `cargo run --example coated_plate` from the crate directory.

## Calls

| Call | Returns |
|---|---|
| `rta`, `rta_spectrum` | R, T and A, for one wavelength or a grid |
| `rta_spectrum_polarized` | R, T and A over a coherent band in just one polarization, `Polarization::S` or `Polarization::P` |
| `rta_mixed`, `rta_spectrum_mixed` | R, T and A with a `bool` per layer, `true` for incoherent propagation |
| `prepare_rta_spectrum`, `prepare_rta_spectrum_mixed` | A reusable spectrum for trying different thicknesses |
| `ellipsometry`, `ellipsometry_spectrum` | Reflection Ψ and Δ in degrees |
| `ellipsometry_jacobian`, `ellipsometry_jacobian_spectrum` | Both angles and their thickness derivatives in degrees per nm |
| `jacobian`, `jacobian_spectrum` | Powers and their derivatives in each layer's thickness |
| `hessian`, `hessian_spectrum` | The Jacobian and second thickness derivatives |
| `needle_scan`, `needle_scan_spectrum` | Power derivatives for the insertion of a thin candidate layer |
| `phase`, `phase_spectrum` | Phase, GD, GDD and TOD of r and t |
| `phase_jacobian`, `phase_jacobian_spectrum` | Phase quantities and their thickness derivatives |
| `monitor_curve`, `deposition_spectra`, `growing_stack` | Coated-surface powers during deposition |
| `coefficients`, `coefficient_jets` | Complex amplitudes or their Taylor jets |
| `coefficient_thickness_jets` | Complex r and t jets and one derivative jet per layer for each amplitude |
| `coefficient_phase_dispersion` (also `coefficient_phase`), `coefficient_phase_thickness_derivatives` | Phase, GD, GDD, TOD and thickness derivatives from one coefficient's jets |
| `field_profile`, `interface_admittances` | Electric field through the stack and the admittance at its interfaces |

Wavelengths and thicknesses are in nm. Angles are in degrees from the normal. Layers run from the incident medium to the substrate. Refractive indices are `n + ik`, with positive `k` for absorption. `RtaOptions` defaults to the mean of s and p at normal incidence. Phase calls require s or p at oblique incidence. The reported phase is in radians, with GD, GDD and TOD in fs, fs² and fs³.

[MIT licence](https://github.com/aai2k/tmmcore/blob/main/LICENSE) © Andrey Achapovsky
