# tmmcore

Transfer-matrix method for multilayer thin-film optics, with exact analytic derivatives.

[API reference](https://aai2k.github.io/tmmcore/api/) · [Rust documentation](https://docs.rs/tmmcore) · [Source](https://github.com/aai2k/tmmcore)

Compute R, T and A for absorbing and dispersive stacks, their thickness Jacobian and Hessian, and the needle-insertion P-function. Phase calls give GD, GDD and TOD and their thickness derivatives. Monitoring calls give forward R and T and reverse R as each layer is deposited.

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

The [Rust guide](https://aai2k.github.io/tmmcore/rust/) shows the same stack over a wavelength grid. From the crate directory, run `cargo run --example quarter_wave`.

## Calls

| Call | Returns |
|---|---|
| `rta`, `rta_spectrum` | R, T and A, for one wavelength or a grid |
| `jacobian`, `jacobian_spectrum` | Powers and their derivatives in each layer's thickness |
| `hessian`, `hessian_spectrum` | The Jacobian and second thickness derivatives |
| `needle_scan`, `needle_scan_spectrum` | Power derivatives for the insertion of a thin candidate layer |
| `phase`, `phase_spectrum` | Phase, GD, GDD and TOD of r and t |
| `phase_jacobian`, `phase_jacobian_spectrum` | Phase quantities and their thickness derivatives |
| `monitor_curve`, `deposition_spectra`, `growing_stack` | Coated-surface powers during deposition |
| `coefficients`, `coefficient_jets` | Complex amplitudes or their Taylor jets |
| `field_profile`, `interface_admittances` | Electric field through the stack and the admittance at its interfaces |

Wavelengths and thicknesses are in nm. Angles are in degrees from the normal. Layers run from the incident medium to the substrate. Refractive indices are `n + ik`, with positive `k` for absorption. Power calls default to the mean of s and p at normal incidence. Phase calls require s or p at oblique incidence. The reported phase is in radians, with GD, GDD and TOD in fs, fs² and fs³.

## Verification

`cargo test` checks recorded JavaScript and C reference results, finite differences, closed forms and Essential Macleod reference designs. It also compares field profiles and admittances with JavaScript TFStudio. The tests run from the crate package with the same recorded inputs.

[MIT licence](https://github.com/aai2k/tmmcore/blob/main/LICENSE) © Andrey Achapovsky
