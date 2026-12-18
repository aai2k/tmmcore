---
title: Python guide
---

# Python

See [Conventions](conventions.md) for units, layer order, polarization and the sign of the extinction coefficient.

The wheel includes the C kernel and calls it through ctypes. The [API reference](api.md) lists the arguments and results for each function.

## Install

```bash
pip install tmmcore
```

Wheels are built for Windows (x86-64), macOS (Intel and Apple silicon) and Linux (x86-64 and ARM64, glibc), for Python 3.9 and later. The only dependency is numpy.

See the [Python examples](python-examples.md) for complete scripts and their plots.

## Arguments and results

Start with the stack. The mixed calls take a mask next. Follow with one wavelength in nm or an array for a spectrum, and pass options as keyword arguments. Wherever a call takes several values, such as the wavelengths of a grid call, an index or an angle per wavelength, or the thicknesses of `monitor_curve`, a list or a numpy array will do. A result is a dict of numbers and numpy arrays, whose keys and shapes the [API reference](api.md#results) gives for each call.

## The stack

A dict, the layers ordered from the incident medium toward the substrate:

```python
stack = {"incident": 1.0,
         "substrate": {"n": 1.52},
         "layers": [{"n": 2.35, "k": 0.0005, "d": 58.5},
                    {"n": 1.46, "d": 94.2}]}   # d in nm
```

`n` may also be complex, `n + ik`, with `k` left out: `{"n": 2.35 + 0.0005j, "d": 58.5}`.

## One spectrum

For a single calculation, pass the stack above directly to `rta_spectrum`.

```python
import tmmcore

wavelengths = [450, 550, 650]
result = tmmcore.rta_spectrum(stack, wavelengths)
print(result["R"], result["T"], result["A"])
```

## Trying different thicknesses

If only the thicknesses change, you can prepare the wavelength grid and material data once. For example, try three thicknesses of the first layer while keeping the second layer at 94.2 nm.

```python
with tmmcore.prepare_rta_spectrum(stack, wavelengths) as band:
    for d in [55, 58.5, 62]:
        result = band.evaluate([d, 94.2])
        print(d, result["R"])
```

Each call takes one thickness in nm per layer and returns fresh arrays. The [prepared spectrum](api.md#trying-different-thicknesses) keeps its own copy of the materials, wavelengths, angle and polarization. Prepare again if any of those change. For long grids you can pass `threads=4` to `evaluate`.

## A coated plate

To include the bare back face of a 1 mm plate, use the glass as a layer and air as the exit medium. The detector collects the light returned by both faces. Mark the glass incoherent when its fringes are unresolved.

```python
import tmmcore

plate = {"incident": 1.0, "substrate": 1.0,
         "layers": [{"n": 1.38, "d": 99.64},
                    {"n": 1.52, "d": 1e6, "incoherent": True}]}
spectrum = tmmcore.rta_spectrum(plate, [450, 550, 650], angle=45)
print(spectrum["R"])
```

For a separate mask, use [`rta_mixed` or `rta_spectrum_mixed`](api.md#incoherent-layers).

## Ellipsometry

[`tmmcore.ellipsometry_spectrum(stack, wavelengths, angle=70)`](api.md#ellipsometry) returns `psi_deg` and `delta_deg`. When fitting thicknesses, use `ellipsometry_jacobian_spectrum` to get the same angles plus `d_psi_dd` and `d_delta_dd`. Each row is a wavelength and each column is a layer.

## Amplitudes and fields

Use [`coefficients`, `interface_admittances` and `field_profile`](api.md#amplitudes-and-fields) for the complex amplitudes, the admittance at each interface and a depth profile through a coherent coating. The [coefficient jets](api.md#coefficient-jets) give frequency and thickness derivatives of the complex amplitudes.

## Jets

A jet is a complex array of shape (4,), the Taylor terms $[f,\ f',\ f''/2!,\ f'''/3!]$ of a function of angular frequency, and jets over a grid are an array of shape (…, 4). The jet arithmetic broadcasts over the leading axes as numpy does, so one call builds a material's jets for a whole grid, as `cauchy_jet` in [Indices as jets](api.md#indices-as-jets) does.

## Threads for one spectrum

Pass all the wavelengths for one stack to `rta_spectrum`. For a coherent stack in just s or p, use [`rta_spectrum_polarized`](api.md#rtaspectrumpolarized). For sampled materials, use one-dimensional NumPy arrays for both `n` and `k` in every layer so the package can prepare the whole table at once. For a constant index, a scalar is enough.

The [C kernel](c.md#a-spectrum) in an x86-64 wheel chooses AVX2 or SSE2 at runtime. It processes several wavelengths together even with one thread, for both transparent and absorbing films.

For one long band, try splitting the wavelengths across four or eight native threads.

```python
import numpy as np
import tmmcore

wavelengths = np.linspace(400, 1100, 701)
stack = {"incident": 1.0, "substrate": 1.52,
         "layers": [{"n": 2.1, "k": 0.0005, "d": 65}, {"n": 1.46, "d": 94}] * 20}
spectrum = tmmcore.rta_spectrum(stack, wavelengths, angle=45, threads=4)
```

`threads` is a positive integer that limits this call only, including the calling thread. It defaults to 1. The same keyword works on `rta_spectrum_polarized` and `rta_spectrum_mixed`. The output arrays stay in wavelength order. For short bands, the default often finishes sooner. See the [timings for 1, 4 and 8 threads](comparison.md#threads-for-one-spectrum).

## Running many stacks

Start with `threads=1` inside a pool that already evaluates stacks in parallel. Otherwise each pool worker can start more workers of its own.

For many independent stacks, time a serial loop first. Short tasks can cost more to schedule than to calculate. Threads can help on longer spectra because the C call releases the Python interpreter lock. With processes, create the pool once and keep the arrays in each worker when possible. The [worker timings](comparison.md#python-workers) show how the choice depends on the workload.

## From source

To build the wheel locally, use a checkout and a C compiler.

```bash
git clone https://github.com/aai2k/tmmcore
cd tmmcore
python -m pip install ./python
```

See [Accuracy checks](validation.md#python-and-rust) for the reference cases.
