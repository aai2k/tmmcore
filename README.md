<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)"
          srcset="https://raw.githubusercontent.com/aai2k/tmmcore/main/docs/img/banner-on-dark.png">
  <img alt="tmmcore"
       src="https://raw.githubusercontent.com/aai2k/tmmcore/main/docs/img/banner-on-light.png"
       width="320">
</picture>

**Fast transfer-matrix calculations for thin-film optics**

[JavaScript](https://aai2k.github.io/tmmcore/getting-started/) · [Python](https://aai2k.github.io/tmmcore/python/) · [C](https://aai2k.github.io/tmmcore/c/) · [Rust](https://aai2k.github.io/tmmcore/rust/) · [WebAssembly](https://aai2k.github.io/tmmcore/getting-started/#turning-on-webassembly)

[![npm](https://img.shields.io/npm/v/tmmcore)](https://www.npmjs.com/package/tmmcore) [![PyPI](https://img.shields.io/pypi/v/tmmcore)](https://pypi.org/project/tmmcore/) [![crates.io](https://img.shields.io/crates/v/tmmcore)](https://crates.io/crates/tmmcore) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](./LICENSE)

**[Documentation](https://aai2k.github.io/tmmcore/)** · **[API reference](https://aai2k.github.io/tmmcore/api/)** · **[Benchmarks](https://aai2k.github.io/tmmcore/comparison/#speed-on-one-stack)**

</div>

Calculate reflectance, transmittance and absorptance for s and p polarization across a whole wavelength band in one call. When refining a coating, [prepare the spectrum](https://aai2k.github.io/tmmcore/api/#trying-different-thicknesses) once and pass only the new layer thicknesses at each step.

Layers can be absorbing and dispersive. For a plate coated on both faces, mark the glass layer with `incoherent: true` in `rta` or `rtaSpectrum`. The coatings retain their interference fringes.

tmmcore also computes reflection Ψ and Δ, the electric field inside the stack and exact analytic derivatives for coating design. These include the thickness Jacobian and Hessian and the needle-insertion P-function.

The phase calls give group delay, GDD and third-order dispersion together with their thickness derivatives. The frequency derivatives come from the transfer matrix itself, so they are independent of the wavelength step.

## Install

```bash
npm install tmmcore
```

The package includes two prebuilt [WebAssembly kernels](https://aai2k.github.io/tmmcore/getting-started/#turning-on-webassembly). `tmm_kernel.wasm` works without SIMD. Choose `tmm_kernel_simd.wasm` for faster spectra on engines with SIMD128.

For Python, install with `pip install tmmcore` or see the [Python guide](https://aai2k.github.io/tmmcore/python/).

For Rust, `cargo add tmmcore`. See the [crate README](https://github.com/aai2k/tmmcore/blob/main/rust/README.md) and [Rust documentation on docs.rs](https://docs.rs/tmmcore).

## Use

```js
import { rta } from 'tmmcore';

// A quarter-wave MgF2 layer on glass, at 550 nm, normal incidence.
const stack = {
    incident: 1.0,
    substrate: 1.52,
    layers: [{ n: 1.38, d: 550 / (4 * 1.38) }],   // thickness in nm
};

console.log(rta(stack, 550).R);   // 0.012600790214630274
```

Layers run from the incident medium toward the substrate. In `rtaSpectrum` any n or k can be one value per wavelength. A quarter-half-quarter antireflection coating on BK7-like glass (Macleod, *Thin-Film Optical Filters* 5th ed., ch. 4), with Cauchy indices:

```js
import { rtaSpectrum } from 'tmmcore';

const cauchy = (a, b) => lam => a + b / lam ** 2;
const low = cauchy(1.377, 2000), high = cauchy(2.170, 8000), mid = cauchy(1.680, 5000), glass = cauchy(1.504, 4200);
const lams = Array.from({ length: 151 }, (_, i) => 400 + 2 * i);   // nm

// Quarter, half and quarter wave at 510 nm, the layer facing air first.
const layers = [
    { n: lams.map(low), d: 0.25 * 510 / low(510) },
    { n: lams.map(high), d: 0.5 * 510 / high(510) },
    { n: lams.map(mid), d: 0.25 * 510 / mid(510) },
];
const coated = rtaSpectrum({ incident: 1, substrate: { n: lams.map(glass) }, layers }, lams);

const mean = values => values.reduce((sum, v) => sum + v, 0) / values.length;
console.log(`${(100 * mean(coated.R)).toFixed(2)} %`);   // 0.25 %, against 4.25 % for bare glass
```

Pass all wavelengths to `rtaSpectrum` in one call. It returns both polarizations, plus their mean by default. For a coherent band in just one polarization, use `rtaSpectrumPolarized(stack, lams, { angle: 45, pol: 's' })`. It returns only `R`, `T` and `A`. With a separate mask for thick layers, use `rtaMixed` or `rtaSpectrumMixed`.

Use [`coefficients`, `interfaceAdmittances` and `fieldProfile`](https://aai2k.github.io/tmmcore/api/#amplitudes-and-fields) to get complex amplitudes, admittance and electric field intensity through the coating.

For reflection ellipsometry, use [`ellipsometry` or `ellipsometrySpectrum`](https://aai2k.github.io/tmmcore/api/#ellipsometry) to get Ψ and Δ in degrees. `ellipsometryJacobian` and `ellipsometryJacobianSpectrum` also give the change in each angle per nm of each layer.

For repeated thickness trials, [`prepareRtaSpectrum` and `prepareRtaSpectrumMixed`](https://aai2k.github.io/tmmcore/api/#trying-different-thicknesses) reuse the wavelength grid and materials.

Use [`coefficientJets` and `coefficientThicknessJets`](https://aai2k.github.io/tmmcore/api/#coefficient-jets) for complex amplitudes and their frequency and thickness derivatives. Code using the 0.4 names can follow the [0.6 migration table](https://aai2k.github.io/tmmcore/api/#the-names-of-04).

Angles are in degrees from the normal. The [API reference](https://aai2k.github.io/tmmcore/api/) covers polarization, sampled indices, derivatives and phase.

## Conventions

| | |
|---|---|
| Refractive index | ñ = n + i·k, with **k ≥ 0** for absorbing media |
| Time factor | exp(−iωt), so a wave exp(i(kz − ωt)) decays for k > 0 |
| p-polarized amplitudes | from the tilted admittance n/cos θ, so r_p = r_s at normal incidence, the opposite sign to Born and Wolf's Fresnel r_p |
| Wavelength, thickness | nanometres |
| Angle of incidence | degrees from normal |
| Complex numbers | `[re, im]` pairs, in jets and the primitives |
| Layer order | incident medium first, substrate last |

This is the complex conjugate of Macleod's convention. R, T and A are the same under conjugation; the phase calls report phase in Macleod's convention, as [Units and signs](https://aai2k.github.io/tmmcore/api/#units-and-signs) explains. [Conventions](https://aai2k.github.io/tmmcore/conventions/) covers absorbing incident media and polarization signs.

## Using the C directly

The C in `src/c` is C99 with no dependencies beyond libm. Copy the folder into a project, include `tmmcore.h`, which declares the calls, and compile `tmm_kernel.c`, which includes the other sources:

```bash
cc -std=c99 -O2 -c src/c/tmm_kernel.c
```

The [C examples](https://aai2k.github.io/tmmcore/c-examples/) show how to read the output arrays.

## Licence

[MIT](./LICENSE) © Andrey Achapovsky

Built for and used by [TFStudio](https://github.com/aai2k/TFStudio), an open-source optical coating design application.
