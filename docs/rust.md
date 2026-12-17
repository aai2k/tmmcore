# Rust

```sh
cargo add tmmcore
```

The crate requires Rust 1.87 or later. The [API reference](api.md) has Rust tabs next to JavaScript, Python and C. [Rustdoc](https://docs.rs/tmmcore) lists every exported type and function.

## A quarter-wave coating

```rust
--8<-- "rust/examples/quarter_wave.rs"
```

The refractive index is `Complex64::new(n, k)`. This example prints a reflectance of about 0.0126. `RtaOptions::default()` selects the mean of s and p at normal incidence.

## The same coating over a wavelength grid

```rust
use tmmcore::{Complex64, GridValues, Layer, PowerPolarization, RtaOptions, Stack, TmmError, rta_spectrum};

fn main() -> Result<(), TmmError> {
    let constant = |n| GridValues::Constant(Complex64::new(n, 0.0));
    let layers = [Layer {
        index: constant(1.38),
        thickness_nm: 550.0 / (4.0 * 1.38),
    }];
    let stack = Stack {
        incident: constant(1.0),
        substrate: constant(1.52),
        layers: &layers,
    };
    let wavelengths = [450.0, 500.0, 550.0, 600.0, 650.0];
    let options = RtaOptions {
        angle_deg: GridValues::Constant(45.0),
        polarization: PowerPolarization::S,
    };
    let result = rta_spectrum(&stack, &wavelengths, options)?;
    println!("{:?}", result.rta.reflectance);
    Ok(())
}
```

Each medium can use `GridValues::Samples(&indices)` for dispersive indices, in wavelength order. The angle can use `GridValues::Samples(&angles)` as well. `result.rta` holds the selected power channels. `result.s` and `result.p` hold the individual polarizations.

## Phase and deposition

For phase, give each medium as a [`Jet`](https://docs.rs/tmmcore/latest/tmmcore/struct.Jet.html) in angular frequency. Use `Jet::constant(index)` for a nondispersive medium. `PhaseOptions` takes an angle in degrees or the sine of the incident angle as a jet. Choose s or p if the angle is oblique. The grid calls return one result per wavelength, with `None` for an undefined side.

To sample a growing layer, use `monitor_curve` at a single wavelength or keep a `GrowingStack` over a wavelength grid. Set the material once with `set_top` and call `sample` for as many thicknesses as needed. `deposition_spectra` returns one row per deposition step, starting at the substrate. Each row follows the wavelength order.

## Amplitudes, fields and admittance

Use `coefficients` for the complex amplitudes of a single polarization and `coefficient_jets` for their angular-frequency Taylor jets. Use `field_profile` for electric field through the stack and `interface_admittances` for the admittance seen at its interfaces. These calls use the same [optical conventions](getting-started.md#conventions).

## Verification

Run `cargo test` from the crate directory. The tests compare the Rust results with recorded JavaScript and C results, closed forms and [Essential Macleod reference designs](validation.md#against-essential-macleod). They check derivatives against finite differences and compare field profiles and admittances with the JavaScript version of TFStudio. The crate includes the reference data.
