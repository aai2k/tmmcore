# tmmcore

Calculate reflectance, transmittance and absorptance for a thin-film stack, from a single coated surface to a plate coated on both faces. Start with [Conventions](conventions.md) for units and signs. The [API reference](api.md) shows the same calculation in four languages.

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

| Task | Start with |
|---|---|
| Find R, T and A at one wavelength or across a band | [Power and spectra](api.md#r-t-and-a) |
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
