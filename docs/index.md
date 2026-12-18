# tmmcore

tmmcore is a fast transfer-matrix library for thin-film optics in JavaScript, Python, C, Rust and WebAssembly.

Calculate reflectance, transmittance and absorptance for both polarizations across a whole wavelength band in one call. For coating design, [reuse the same grid and materials](api.md#trying-different-thicknesses) across trials or calculate [exact analytic thickness derivatives](api.md#thickness-derivatives).

In our CPU benchmarks, tmmcore’s Rust implementation was the fastest we tested on all eight [normal-incidence spectra](comparison.md#speed-on-one-stack) and all four [batches of 128 stacks](comparison.md#speed-on-128-stacks).

<div class="grid cards" markdown>

-   __JavaScript__

    Node, browsers and WebAssembly.

    [Guide](getting-started.md) · [Examples](examples.md)

-   __Python__

    NumPy arrays and a C kernel.

    [Guide](python.md) · [Examples](python-examples.md)

-   __Rust__

    Typed stacks and wavelength grids.

    [Guide](rust.md) · [Examples](rust-examples.md)

-   __C__

    C99 and a single public header.

    [Guide](c.md) · [Examples](c-examples.md)

</div>

## Choose a calculation

See [Conventions](conventions.md) for units and signs. The [API reference](api.md) shows each calculation side by side in the supported languages.

| Task | Start with |
|---|---|
| Find R, T and A at one wavelength or across a band | [Power and spectra](api.md#r-t-and-a) |
| Try many sets of thicknesses on the same wavelength grid | [Prepared spectra](api.md#trying-different-thicknesses) |
| Include light returning from the back of a thick plate | [Incoherent layers](api.md#incoherent-layers) |
| Find complex amplitudes, interface admittances or the field inside the stack | [Amplitudes and fields](api.md#amplitudes-and-fields) |
| Calculate reflection Ψ and Δ or fit layer thicknesses to measured angles | [Ellipsometry](api.md#ellipsometry) |
| Differentiate the complex amplitudes | [Coefficient jets](api.md#coefficient-jets) |
| Vary thicknesses or insert a layer | [Thickness derivatives](api.md#thickness-derivatives) and [needle scan](api.md#needle-scan) |
| Calculate phase, group delay, GDD and TOD | [Phase and dispersion](api.md#phase-gd-gdd-and-tod) |
| Follow a coating as it grows | [Monitoring and deposition](api.md#monitoring-and-deposition) |

[![Reflectance of a quarter-wave stack over wavelength and angle of incidence](img/angle-map.svg)](examples.md#wavelength-against-angle-of-incidence)

The [angle map](examples.md#wavelength-against-angle-of-incidence) shows how a mirror's reflection band shifts as the beam tilts. Supply the refractive indices at each wavelength. For a material catalogue and coating design tools, see [TFStudio](https://github.com/aai2k/TFStudio).

## Accuracy and speed

[Accuracy checks](validation.md) cover closed forms, independent calculations and Essential Macleod designs. [Package comparison](comparison.md) covers supported calculations and timings.

## Licence

MIT.
