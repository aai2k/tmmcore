---
title: C guide
---

# C

See [Conventions](conventions.md) for units, layer order, polarization and the sign of the extinction coefficient.

tmmcore needs a C99 compiler and the math library. [`tmmcore.h`](https://github.com/aai2k/tmmcore/blob/main/src/c/tmmcore.h) declares every call. The C tabs in the [API reference](api.md) give the arguments and output sizes.

## Build

Compile `src/c/tmm_kernel.c` once. It includes the other C sources in the directory.

```bash
git clone https://github.com/aai2k/tmmcore
cd tmmcore
cc -std=c99 -O2 -c src/c/tmm_kernel.c -o tmm_kernel.o
```

In your program, add `#include "tmmcore.h"`. Put `src/c` on the include path and link with `tmm_kernel.o` and `-lm`. The [C examples](c-examples.md) show how to build and run two complete programs.

On Linux, this command builds a shared library.

```bash
cc -std=c99 -O2 -shared -fPIC src/c/tmm_kernel.c -lm -o libtmmcore.so
```

On Windows the kernel marks its public functions with `__declspec(dllexport)` for a DLL build.

## One wavelength

Give wavelengths and thicknesses in nm and the angle of incidence in degrees from the normal. The R, T and A calls take `double` values except for the counts and `pol`, which are `int`. For `tmm_rta`, pass `pol = 0` for s or `pol = 1` for p. The three doubles in `out` are reflectance, transmittance and absorptance, in that order, as fractions.

Pass the incident medium and substrate separately, each as two doubles `n, k` with positive `k` for absorption. Pack the `N` layers between them into a flat array of `[n, k, thickness]` triples, starting with the layer facing the incident medium.

## A spectrum

`tmm_rta_spectrum` takes `nLam` wavelengths and returns both polarizations. For a coherent band in just s or p, use [`tmm_rta_spectrum_polarized`](api.md#rtaspectrumpolarized). Supply one angle with `nTheta = 1`, or one per wavelength with `nTheta = nLam`.

On x86-64, a coherent spectrum processes four wavelengths at a time with AVX2 or two with SSE2. The library checks for AVX2 at runtime. Compile for the oldest CPU you support. There is no need to enable AVX2 for the whole program.

The vector calculation starts at the incident side and continues through transparent films with propagating waves. If a film absorbs, needs a grazing or critical-angle calculation, or requires matrix rescaling, the group finishes with the general calculation. Mixed stacks and targets without a vector implementation use the scalar calculation throughout.

- Give `n0arr` and `nsarr` one `[n, k]` pair per wavelength, even for a constant index.
- In `matNK`, put all the pairs for the first layer together, then all those for the second, and so on. In this flat, row-major array, layer `j` at wavelength `i` starts at `2 * (j * nLam + i)`.
- Put the `N` thicknesses in `thick`. For both polarizations, allocate `nLam` doubles per output for `Rs`, `Ts`, `As`, `Rp`, `Tp` and `Ap`. The single-polarization call needs only `R`, `T` and `A`.

For a stack with incoherent layers, call `tmm_rta_mixed` or `tmm_rta_spectrum_mixed`. After `N`, pass an array of `N` doubles in layer order. Use `0.0` for a coherent layer and `1.0` for an incoherent one. Any other value makes every output NaN. Passing `NULL` treats all layers as coherent. Invalid polarization codes give NaN in `tmm_rta_mixed` and `tmm_rta_spectrum_polarized`.

## Memory and errors

You own the input and output arrays and can reuse them when the call returns. Check that the counts match your buffers before calling. The kernel cannot tell how much space you allocated.

If the kernel runs out of working memory, it writes NaN to the outputs. Two calls report allocation failure separately. `tmm_deposition_spectra` returns 0 and leaves its outputs untouched. `tmm_growing_stack_create` returns `NULL`. On success, the growing stack copies the data it needs. Release the handle with `tmm_growing_stack_free`.
## Amplitudes and fields

The reference gives the [C buffer layouts for complex amplitudes, interface admittances and field profiles](api.md#amplitudes-and-fields). Use the [coefficient jets](api.md#coefficient-jets) to keep frequency derivatives through third order.
