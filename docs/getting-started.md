---
title: JavaScript and WebAssembly guide
---

# JavaScript and WebAssembly

## Install

```bash
npm install tmmcore
```

The module works on import in Node and in a browser bundle. The optional [WebAssembly kernel](#turning-on-webassembly) ships prebuilt.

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

## Amplitudes and fields

Use [`coefficients`, `interfaceAdmittances` and `fieldProfile`](api.md#amplitudes-and-fields) for complex amplitudes, the admittance at each interface and the electric field through a coating. Each method takes the same arguments on a WebAssembly instance.

## Turning on WebAssembly

Plain JavaScript shares the phase calculation between s and p on coherent spectra. The optional WebAssembly kernel can also process two wavelengths at once using SIMD128. Both expose the same calls.

=== "Node"

    ```js
    import { readFileSync } from 'node:fs';
    import { createRequire } from 'node:module';
    import { instantiateTmmWasm } from 'tmmcore';

    const require = createRequire(import.meta.url);
    const bytes = readFileSync(require.resolve('tmmcore/tmm_kernel.wasm'));
    const kernel = await instantiateTmmWasm(WebAssembly.validate(bytes)
        ? bytes
        : readFileSync(require.resolve('tmmcore/tmm_kernel_scalar.wasm')));

    const { R, T, A } = kernel.rta(stack, 550);
    ```

=== "Browser"

    ```js
    import { initTmmWasmFromUrl, getTmmWasm, rta } from 'tmmcore';

    // Resolves false, without throwing, if the file is missing or fails to load.
    const ok = await initTmmWasmFromUrl('/tmm_kernel.wasm');

    const { R } = ok ? getTmmWasm().rta(stack, 550) : rta(stack, 550);
    ```

    Serve `tmm_kernel.wasm` as a static asset. If the browser lacks SIMD128, the example uses JavaScript. To use WebAssembly on those browsers, serve `tmm_kernel_scalar.wasm` and pass its URL instead.

Instances are not shared between threads, since there is no shared memory. Each worker instantiates its own from the same bytes.

Each `Spectrum` call transfers the whole grid to WebAssembly at once.

## Next

- [API reference](api.md), every call and what it returns
- [Examples](examples.md), runnable scripts from a single layer to a needle scan
- [Accuracy checks](validation.md)
