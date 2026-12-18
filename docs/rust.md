---
title: Rust guide
---

# Rust

## Install

```sh
cargo add tmmcore
```

The crate requires Rust 1.87 or later. [Rustdoc](https://docs.rs/tmmcore) lists the public types and functions. The [API reference](api.md) puts Rust beside the other languages.

## Stacks and materials

A `Stack` borrows a slice of `Layer` values, starting at the illuminated face. The incident medium and the exit medium (`substrate`) extend to infinity. Supply the refractive index as `Complex64::new(n, k)`, with positive `k` for absorption. All wavelengths and thicknesses are in nm.

Use `rta` at one wavelength. `RtaOptions::default()` selects normal incidence and the mean of s and p. To select a polarization, set `polarization` to `PowerPolarization::S` or `PowerPolarization::P`. Set `angle_deg` in degrees from the normal.

## Wavelength grids

Use `rta_spectrum` with a `SpectralStack`. Wrap each index in `GridValues::Constant` for one value across the band, or pass `GridValues::Samples(&indices)` in wavelength order. The angle accepts the same two choices. Index and angle samples must match the wavelength count.

`result.rta` holds the selected power channels, and `result.s` and `result.p` hold both polarizations. Each channel has `reflectance`, `transmittance` and `absorptance` vectors of fractions. For a coherent band in just one polarization, use [`rta_spectrum_polarized`](api.md#rtaspectrumpolarized) with `Polarization::S` or `Polarization::P`. The calls return `Result`, so a program can propagate a `TmmError` with `?`.

On x86-64, coherent spectra use AVX2 for groups of four wavelengths when available and SSE2 for pairs. Transparent and absorbing films both use this path. Trigonometric functions still run per wavelength. A remaining single wavelength uses the scalar calculation. Other architectures use the scalar calculation for the whole grid.

## Trying different thicknesses

For repeated calculations with the same materials, wavelengths and angles, [`prepare_rta_spectrum`](api.md#trying-different-thicknesses) returns an owned `PreparedRtaSpectrum`. Call `band.evaluate(&thicknesses_nm)?` with one thickness per layer in incident-first order. Each call returns an independent `RtaSpectrum`. You can share the prepared spectrum between threads.

## Coated plates

Put the glass between its coatings in the layer slice, with the exit medium after the back coating. Pass one boolean per layer to [`rta_mixed` or `rta_spectrum_mixed`](api.md#incoherent-layers). Each `true` marks a layer whose fringes the measurement averages out. Use the [Rust examples](rust-examples.md) to run a single surface and a plate coated on both faces.

## Ellipsometry

Use [`ellipsometry` or `ellipsometry_spectrum`](api.md#ellipsometry) for Ψ and Δ in reflection. Set the angle and Δ convention in `EllipsometryOptions`. For a thickness fit, `ellipsometry_jacobian_spectrum` returns both angles and both derivatives in wavelength order, one derivative per layer.

## Phase and deposition

For phase, give each medium as a [`Jet`](https://docs.rs/tmmcore/latest/tmmcore/struct.Jet.html) in angular frequency. Use `Jet::constant(index)` for a nondispersive medium. `PhaseOptions` takes an angle in degrees or the sine of the incident angle as a jet. Choose s or p if the angle is oblique. The grid calls return one result per wavelength, with `None` for an undefined side.

To sample a growing layer, use `monitor_curve` at a single wavelength or keep a `GrowingStack` over a wavelength grid. Set the material once with `set_top` and call `sample` for as many thicknesses as needed. `deposition_spectra` returns one row per deposition step, starting at the substrate. Each row follows the wavelength order.

## Amplitudes, fields and admittance

Use [`coefficients`](api.md#amplitudes-and-fields) for the complex amplitudes of a single polarization and [`coefficient_jets`](api.md#coefficient-jets) for their angular-frequency Taylor jets. Use `field_profile` for electric field through the stack and `interface_admittances` for the admittance seen at its interfaces. These calls use the same [optical conventions](conventions.md).
