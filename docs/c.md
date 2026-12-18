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

When a film absorbs or the wave becomes evanescent, the kernel switches to complex matrix arithmetic and continues processing wavelengths together. A group can finish in scalar code if it needs the grazing or critical-angle correction, large attenuation handling or matrix rescaling. Mixed stacks and targets without a vector implementation use the scalar calculation throughout.

- Give `n0arr` and `nsarr` one `[n, k]` pair per wavelength, even for a constant index.
- In `matNK`, put all the pairs for the first layer together, then all those for the second, and so on. In this flat, row-major array, layer `j` at wavelength `i` starts at `2 * (j * nLam + i)`.
- Put the `N` thicknesses in `thick`. For both polarizations, allocate `nLam` doubles per output for `Rs`, `Ts`, `As`, `Rp`, `Tp` and `Ap`. The single-polarization call needs only `R`, `T` and `A`.

For a stack with incoherent layers, call `tmm_rta_mixed` or `tmm_rta_spectrum_mixed`. After `N`, pass an array of `N` doubles in layer order. Use `0.0` for a coherent layer and `1.0` for an incoherent one. Any other value makes every output NaN. Passing `NULL` treats all layers as coherent. Invalid polarization codes give NaN in `tmm_rta_mixed` and `tmm_rta_spectrum_polarized`.

## Trying different thicknesses

If you already have the packed arrays, you can keep calling `tmm_rta_spectrum` with a different `thick` array. Use [`tmm_prepare_rta_spectrum`](api.md#trying-different-thicknesses) when you want the kernel to own a copy of the fixed inputs. One handle can serve concurrent evaluations with separate output buffers. Release the handle after they finish.

For example, try two thicknesses for a single film. Include `<stdio.h>` for `printf`. Here the six output arrays each hold `nLam` doubles. Read the results before the next call overwrites them.

```c
tmm_prepared_rta_spectrum *band = tmm_prepare_rta_spectrum(
    lambdas, nLam, &angle_deg, 1, n0arr, nsarr, matNK, 1, NULL);
if (!band) return 1;
double trials[] = {90, 100};
for (int i = 0; i < 2; ++i) {
    if (!tmm_prepared_rta_spectrum_evaluate(band, &trials[i], 1, 1,
                                            Rs, Ts, As, Rp, Tp, Ap)) {
        tmm_prepared_rta_spectrum_free(band);
        return 1;
    }
    printf("%g nm, first wavelength R = %g\n", trials[i], (Rs[0] + Rp[0]) / 2);
}
tmm_prepared_rta_spectrum_free(band);
```

## Threads for one spectrum

The ordinary spectrum calls run on the calling thread. To split a grid into ranges, use [`tmm_rta_spectrum_threaded`](api.md#rtaspectrum) with a positive thread limit, including the caller. For both polarizations at a single angle with four threads, use

```c
int ranges = tmm_rta_spectrum_threaded(lambdas, nLam, &angle_deg, 1, -1,
                                       n0arr, nsarr, matNK, thick, N, NULL, 4,
                                       Rs, Ts, As, Rp, Tp, Ap);
```

The call waits for every range and returns the number of ranges used. The system may run fewer threads. Windows uses the system thread pool. On POSIX, compile and link with `-pthread` and define `TMM_USE_PTHREADS` when compiling the kernel. For example, on Linux use

```bash
cc -std=c99 -O2 -ffp-contract=off -DTMM_USE_PTHREADS -pthread -shared -fPIC src/c/tmm_kernel.c -lm -o libtmmcore.so
```

A plain POSIX build runs the same call serially. The threaded entry point is available only in native builds. Use a separate output buffer for each channel and keep all inputs unchanged until the call returns.

## Memory and errors

You own the input and output arrays and can reuse them when the call returns. Check that the counts match your buffers before calling. The kernel cannot tell how much space you allocated.

If the kernel runs out of working memory, it writes NaN to the outputs. `tmm_rta_spectrum_threaded` also returns 0. `tmm_deposition_spectra` returns 0 and leaves its outputs untouched. `tmm_growing_stack_create` returns `NULL`. On success, the growing stack copies the data it needs. Release the handle with `tmm_growing_stack_free`.

## Ellipsometry

[`tmm_ellipsometry` and `tmm_ellipsometry_spectrum`](api.md#ellipsometry) write a pair of angles `[Ψ, Δ]` in degrees for each wavelength. Use `tmm_ellipsometry_jacobian_spectrum` to get both angles and their thickness derivatives in separate arrays. The input material tables have the same layout as for `tmm_rta_spectrum`.

## Amplitudes and fields

The reference gives the [C buffer layouts for complex amplitudes, interface admittances and field profiles](api.md#amplitudes-and-fields). Use the [coefficient jets](api.md#coefficient-jets) to keep frequency derivatives through third order.
