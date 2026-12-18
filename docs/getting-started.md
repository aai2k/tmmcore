---
title: JavaScript and WebAssembly guide
---

# JavaScript and WebAssembly

## Install

```bash
npm install tmmcore
```

The module works on import in Node and in a browser bundle. Both optional [WebAssembly kernels](#turning-on-webassembly) ship prebuilt.

For code using the 0.4 names, see the [0.6 migration table](api.md#the-names-of-04). The four [coefficient helpers](api.md#coefficient-jets) remain available.

## Conventions

Use nanometres for wavelength and thickness, and degrees from the normal for angles. List layers from the incident medium to the substrate. Use positive `k` for loss. Complex numbers in coefficient results, jets and low-level primitives are `[re, im]` pairs.

The shared [Conventions](conventions.md) page explains the time factor, p-polarization sign, absorbing incident media and phase units.

## Describing a stack

A stack is the incident medium, the substrate and the layers between them, ordered from the incident medium toward the substrate. A layer is `{ n, k, d }`, with `k` left out when it is 0.

```js
import { rta } from 'tmmcore';

const stack = {
    incident: 1,
    substrate: 1.52,
    layers: [
        { n: 1.38, d: 92.4 },    // outermost, facing the incident medium
        { n: 2.20, d: 115.9 },
        { n: 1.70, d: 75.0 },    // innermost, against the substrate
    ],
};

const { R, T, A } = rta(stack, 550);
```

The incident medium and the substrate are semi-infinite and have no thickness: each is a number, or `{ n, k }` when it absorbs.

tmmcore has no material data: give it the index at the wavelengths you evaluate. Over a grid, any `n` or `k` can be a list with one value per wavelength.

```js
import { rtaSpectrum } from 'tmmcore';

const wavelengths = [450, 500, 550, 600, 650];
const nSiO2 = lam => 1.46 + 3000 / (lam * lam);   // a Cauchy formula, lam in nm

const layers = [{ n: wavelengths.map(nSiO2), d: 94.2 }];
const { R } = rtaSpectrum({ incident: 1, substrate: 1.52, layers }, wavelengths);
```

## A thick glass plate

A measurement that includes the back face needs an exit medium behind the glass. Use the glass as a layer, with `d` still in nm. Mark it incoherent if the measurement averages out its interference fringes.

```js
const plate = {
    incident: 1,
    substrate: 1,
    layers: [...stack.layers, { n: 1.52, d: 1e6, incoherent: true }],
};
const spectrum = rtaSpectrum(plate, wavelengths, { angle: 45 });
```

The [coated plate example](examples.md#a-coated-plate-with-a-bare-back-face) compares the front coating alone with the whole part. For a separate mask, use [`rtaMixed` or `rtaSpectrumMixed`](api.md#incoherent-layers).

## Polarization

`pol` is `'s'`, `'p'`, or `'avg'`, the mean of the two, which is natural light. The R/T, derivative and needle calls take `'avg'` when it is left out:

```js
rta(stack, 550, { angle: 45 }).R;              // natural light
rta(stack, 550, { angle: 45, pol: 's' }).R;
```

`rtaSpectrum` returns `Rs` and `Rp` beside `R`, so one call gives all three. If you need only one polarization of a coherent stack, use [`rtaSpectrumPolarized`](api.md#rtaspectrumpolarized) with `pol` set to `'s'` or `'p'`.

The phase calls take `'s'` or `'p'`. At normal incidence, where the two are the same, `pol` may be left out.

## Trying different thicknesses

For one spectrum use `rtaSpectrum(stack, wavelengths)`. If you want to vary the thicknesses, [`prepareRtaSpectrum`](api.md#trying-different-thicknesses) copies the materials and grid once. Each `evaluate` call takes a thickness in nm for every layer and returns the usual R, T and A arrays. The same calls work on a WebAssembly instance.

## Ellipsometry

Use [`ellipsometry(stack, 632.8, { angle: 70 })`](api.md#ellipsometry) for Ψ and Δ in reflection. `ellipsometryJacobianSpectrum` also returns their thickness derivatives over a band. The same methods work on a WebAssembly instance. See [oxide on silicon](examples.md#ellipsometry-of-an-oxide-on-silicon) for a complete example.

## Amplitudes and fields

Use [`coefficients`, `interfaceAdmittances` and `fieldProfile`](api.md#amplitudes-and-fields) for complex amplitudes, the admittance at each interface and the electric field through a coating. Each method takes the same arguments on a WebAssembly instance.

## Turning on WebAssembly

Plain JavaScript shares the phase calculation between s and p on coherent spectra. Each WebAssembly kernel offers the same calls and takes a whole wavelength grid in one call.

Serve the WebAssembly files from the same package version as the JavaScript. If a browser still has the 0.6.0 kernel cached, ordinary R, T and A calls continue to use WebAssembly. Prepared spectra and ellipsometry run in JavaScript until the cache refreshes.

- `tmm_kernel.wasm` works on engines without SIMD. Existing code can keep loading this file.
- `tmm_kernel_simd.wasm` requires SIMD128. It can process two wavelengths together in transparent and absorbing films.

=== "Node"

    To use SIMD when available, check the module before instantiating it.

    ```js
    import { readFileSync } from 'node:fs';
    import { createRequire } from 'node:module';
    import { instantiateTmmWasm } from 'tmmcore';

    const require = createRequire(import.meta.url);
    const simd = readFileSync(require.resolve('tmmcore/tmm_kernel_simd.wasm'));
    const kernel = await instantiateTmmWasm(WebAssembly.validate(simd)
        ? simd
        : readFileSync(require.resolve('tmmcore/tmm_kernel.wasm')));

    const { R, T, A } = kernel.rtaSpectrum(stack, wavelengths);
    ```

=== "Browser"

    Serve the SIMD module as a static asset. This example falls back to JavaScript if the browser lacks SIMD128 or the file fails to load.

    ```js
    import { initTmmWasmFromUrl, getTmmWasm, rtaSpectrum } from 'tmmcore';

    const ok = await initTmmWasmFromUrl('/tmm_kernel_simd.wasm');
    const { R } = ok ? getTmmWasm().rtaSpectrum(stack, wavelengths)
                     : rtaSpectrum(stack, wavelengths);
    ```

    To use WebAssembly on browsers without SIMD128, serve `tmm_kernel.wasm` and pass its URL instead. Choose the URL before calling `initTmmWasmFromUrl`. It caches the first promise even if loading fails.

Instances are not shared between threads, since there is no shared memory. Each worker instantiates its own from the same bytes.

## Next

- [API reference](api.md), every call and what it returns
- [Examples](examples.md), runnable scripts from a single layer to a needle scan
- [Accuracy checks](validation.md)
