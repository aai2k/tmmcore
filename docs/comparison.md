# Comparison with other packages

How long does it take to calculate a spectrum in each language? The tables below give wall time in **milliseconds** for the same wavelength band in s and p. Lower is faster. All measurements are on CPU.

We used Windows 11 with an AMD Ryzen 7 260 (8 cores, 16 hardware threads). The beamsplitter timings compare the released packages with the **18 December 2026 source build**. The [single-stack](#speed-on-one-stack), batch and worker comparisons below use the [17 December build](https://github.com/aai2k/tmmcore/commit/2e5b994f6f3c6b55c200c2fefebe25d0bb113cea). See [how we timed those comparisons](#how-the-timing-was-done).

## A 50:50 beamsplitter at 45°

The [39-layer plate in TFStudio’s Coating Library](https://github.com/aai2k/TFStudio/blob/2b91e495c22010a84f63616b0c53d3cc215e6903/app/src/utils/coatingLibrary/builtin/beamsplittersAndPolarizers.ts#L279-L343) uses TiO₂, Al₂O₃ and MgF₂ on BK7. We calculated R, T and A for s and p at 1,001 wavelengths from 525 to 575 nm, with light incident from air. Each call used one thread.

| Implementation | Release | Release (ms) | Source (ms) | Speedup |
|---|---|---:|---:|---:|
| Rust | 0.2.0 | 1.765 | 0.904 | 1.95× |
| C | 0.6.0 | 4.677 | 1.008 | 4.65× |
| Python | 0.6.0 | 5.143 | 1.414 | 3.62× |
| WebAssembly | 0.6.0 | 5.087 | 1.480 | 3.48× |
| JavaScript | 0.6.0 | 83.754 | 56.152 | 1.51× |

The transparent films let the native kernels process four wavelengths together on this CPU. WebAssembly SIMD128 processes two. Plain JavaScript shares one phase calculation between s and p. The gain depends on the coating. Replacing TiO₂ with absorbing Ta₂O₅ in the same stack left the C and Python times within 5% of their previous values.

We sampled the built-in indices before timing, kept the BK7 extinction coefficient and passed layers in incident-first order. We warmed each build and alternated the order over ten pairs of batches. Times are medians per spectrum. Speedup is the median of the ten paired ratios. The [individual measurements](https://github.com/aai2k/tmmcore/blob/main/benchmarks/results_splitter.json) also include the same stack at normal incidence.

## Speed on one stack

Each row covers 400 to 1100 nm at normal incidence. The 71-point grid steps by 10 nm and the 701-point grid by 1 nm. The four designs are a four-layer antireflection coating, a 21-layer mirror, seven layers including silver, and a 40-layer stack.

### tmmcore by language

One call per spectrum, one thread per call. At normal incidence the two polarizations have the same admittance. The kernel can reuse their common result. At an angle, both polarizations require separate work.

<!-- core-single -->

| Layers × points | JavaScript | WASM | Python | Rust | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 0.356 | 0.029 | 0.060 | 0.010 | 0.020 |
| 21 × 71 | 1.555 | 0.112 | 0.156 | 0.038 | 0.090 |
| 7 (Ag) × 71 | 0.582 | 0.044 | 0.076 | 0.015 | 0.032 |
| 40 × 71 | 3.007 | 0.205 | 0.273 | 0.068 | 0.168 |
| 4 × 701 | 3.680 | 0.244 | 0.269 | 0.087 | 0.198 |
| 21 × 701 | 16.82 | 1.106 | 1.505 | 0.338 | 0.913 |
| 7 (Ag) × 701 | 6.222 | 0.398 | 0.390 | 0.131 | 0.316 |
| 40 × 701 | 47.33 | 2.991 | 1.925 | 0.618 | 1.735 |

<!-- /core-single -->

### Python packages

In the two columns with paired timings, read **one thread / default threads**. tmmcore and Byrnes’ `tmm` use one thread per call. `tmmax` uses JAX defaults and its own material data.

<!-- python-single -->

| Layers × points | tmmcore | tmm_faster | tmm_fast | Byrnes | tmmax |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 0.060 | 0.080 / 0.018 | 9.141 / 5.590 | 8.203 | 8.620 |
| 21 × 71 | 0.156 | 0.341 / 0.047 | 11.09 / 6.516 | 26.30 | 9.264 |
| 7 (Ag) × 71 | 0.076 | 0.127 / 0.023 | 9.814 / 5.783 | 18.48 | 9.186 |
| 40 × 71 | 0.273 | 0.662 / 0.083 | 12.47 / 8.667 | 76.12 | 10.54 |
| 4 × 701 | 0.269 | 0.831 / 0.111 | 37.19 / 31.96 | 136.7 | 10.49 |
| 21 × 701 | 1.505 | 5.216 / 0.390 | 46.57 / 36.87 | 438.9 | 20.30 |
| 7 (Ag) × 701 | 0.390 | 1.272 / 0.168 | 24.25 / 43.58 | 192.6 | 18.73 |
| 40 × 701 | 1.925 | 6.358 / 0.704 | 34.45 / 31.76 | 769.1 | 26.57 |

<!-- /python-single -->

## Speed on 128 stacks

Each batch uses the same 128 sets of thicknesses in every language, with a 10% standard deviation around the nominal thicknesses. The times cover the entire batch on the 71-point grid.

### tmmcore by language

<!-- core-batch -->

| Layers × points | JavaScript | WASM | Python | Rust | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 49.96 | 3.986 | 8.154 | 1.250 | 2.636 |
| 21 × 71 | 229.2 | 17.11 | 22.18 | 4.997 | 12.93 |
| 7 (Ag) × 71 | 81.26 | 10.30 | 10.46 | 1.921 | 4.605 |
| 40 × 71 | 626.0 | 51.01 | 37.85 | 9.446 | 25.72 |

<!-- /core-batch -->

### Python packages

`tmm_fast` takes all 128 stacks together, once per polarization. The other drivers loop over the stacks. Paired timings again show **one thread / default threads**. The batch test excludes `tmmax`.

<!-- python-batch -->

| Layers × points | tmmcore | tmm_faster | tmm_fast | Byrnes |
| --- | ---: | ---: | ---: | ---: |
| 4 × 71 | 8.154 | 10.86 / 2.585 | 28.45 / 17.88 | 1071.2 |
| 21 × 71 | 22.18 | 45.96 / 7.039 | 97.29 / 45.80 | 3352.1 |
| 7 (Ag) × 71 | 10.46 | 17.09 / 3.349 | 39.01 / 20.94 | 1482.3 |
| 40 × 71 | 37.85 | 85.66 / 12.48 | 193.0 / 96.94 | 6459.5 |

<!-- /python-batch -->

## Python workers

Start with one `rta_spectrum` call per stack. For short spectra, a plain loop can finish before a pool has dispatched the same work. For longer spectra, threads can overlap the C calls. Processes can also run the Python work in parallel, but copying large arrays between processes costs time.

At normal incidence we compared **warm pools** with a serial loop on 128 independent stacks. Each layer supplied separate NumPy arrays for `n` and `k`, the `separate` mode in `bench_python_workers.py`. The `process` runs use the same inputs. Each cell shows the median speedup in three paired trials on the same input. A value below 1 means the serial loop finished sooner. Threads take one task per stack. Processes receive one chunk per worker and keep the input arrays locally.

| Layers × points | 2 threads | 3 threads | 8 threads | 8 processes |
|---|---:|---:|---:|---:|
| 4 × 71 | 0.69× | 0.67× | 0.69× | 2.65× |
| 21 × 701 | 1.78× | 2.46× | 3.60× | 4.94× |

Repeating the run gave 3.01× for eight threads on the longer spectra. The process result varied more. The serial loop took 135 ms in one run and 280 ms in the other, while the eight-process times were 27 and 32 ms. Use the timings as a guide for choosing what to measure on your machine.

### Preparing the layer table

We also timed two ways of preparing sampled `n` and `k` arrays with the **same local C library**. The first converts each layer separately. The current source converts the layer table as a whole. Each time below is the median of three runs of 128 stacks at 30° on the machine above.

| Layers × wavelengths | Serial, per layer | Serial, whole table | 8 threads, per layer | 8 threads, whole table |
|---|---:|---:|---:|---:|
| 4 × 71 | 12.44 ms | 10.77 ms | 13.58 ms | 12.51 ms |
| 21 × 701 | 271.01 ms | 259.56 ms | 91.82 ms | 50.85 ms |

Eight threads gave a 5.1× speedup over the new serial loop for the longer spectra. The short spectra still finished fastest in a serial loop.

To repeat the experiment, install the wheel from this checkout and run `python benchmarks/bench_python_workers.py --compare-layers`. Without the option, the script checks the spectra against a serial loop, then times warm thread and process pools. Each timed task returns one number. Measure with your own output sizes before choosing a pool.

## Accuracy

### tmmcore by language

These are the largest absolute differences in R and T across each normal-incidence spectrum, compared with Byrnes’ `tmm` 0.2.0. The Python and C calls use the same compiled library and returned identical values in all six output arrays.

<!-- accuracy -->

| Layers × points | JavaScript | WASM | Python and C | Rust |
| --- | ---: | ---: | ---: | ---: |
| 4 × 71 | 2.1e-15 | 2.1e-15 | 2.1e-15 | 2.1e-15 |
| 21 × 71 | 1.2e-14 | 1.2e-14 | 1.2e-14 | 1.2e-14 |
| 7 (Ag) × 71 | 1.4e-15 | 1.6e-15 | 1.6e-15 | 1.6e-15 |
| 40 × 71 | 1.7e-14 | 1.7e-14 | 1.7e-14 | 1.7e-14 |
| 4 × 701 | 2.6e-15 | 2.6e-15 | 2.6e-15 | 2.6e-15 |
| 21 × 701 | 2.4e-14 | 2.4e-14 | 2.4e-14 | 2.4e-14 |
| 7 (Ag) × 701 | 3.1e-15 | 3.1e-15 | 2.8e-15 | 2.8e-15 |
| 40 × 701 | 8.6e-14 | 8.6e-14 | 8.6e-14 | 8.6e-14 |

<!-- /accuracy -->

### Oblique incidence and other packages

The following check uses the same reference spectra at 0°, 30° and 60°. The final column is the larger of the JavaScript and WebAssembly errors. Run `npm run compare` at the repository root, then `python compare_tmm_faster.py` in `benchmarks/`. The [accuracy checks](validation.md#against-byrnes-tmm) also cover amplitudes and [incoherent layers](validation.md#coated-plates-and-multiple-thick-layers).

| Case | Angle | `tmm_faster` | JS and WASM |
|---|--:|--:|--:|
| 4-layer, 71 pts | 0° | 2.2e-15 | 2.1e-15 |
| 21-layer, 71 pts | 0° | 1.1e-14 | 1.2e-14 |
| 7-layer with Ag, 71 pts | 0° | 3.2e-15 | 1.6e-15 |
| 40-layer, 71 pts | 0° | 2.2e-14 | 1.7e-14 |
| 4-layer, 701 pts | 0° | 2.4e-15 | 2.6e-15 |
| 21-layer, 701 pts | 0° | 2.1e-14 | 2.4e-14 |
| 7-layer with Ag, 701 pts | 0° | 3.6e-15 | 3.1e-15 |
| 40-layer, 701 pts | 0° | 9.2e-14 | 8.6e-14 |
| 4-layer, 71 pts | 30° | 2.0e-15 | 2.3e-15 |
| 21-layer, 71 pts | 30° | 1.3e-14 | 1.7e-14 |
| 7-layer with Ag, 71 pts | 30° | 3.0e-15 | 2.0e-15 |
| 40-layer, 71 pts | 30° | 3.6e-14 | 5.4e-14 |
| 4-layer, 71 pts | 60° | 2.9e-15 | 2.4e-15 |
| 21-layer, 71 pts | 60° | 1.7e-14 | 1.5e-14 |
| 7-layer with Ag, 71 pts | 60° | 3.1e-15 | 2.6e-15 |
| 40-layer, 71 pts | 60° | 1.0e-13 | 8.1e-14 |

All cases start in air. For a wave entering from an [absorbing medium](validation.md#an-absorbing-incident-medium), tmmcore uses the real transverse wavevector. Byrnes’ implementation requires a real value of $n_0 \sin\theta_0$. The timing results for `tmm_fast` and `tmmax` carry no accuracy claim.

## What each package does

| Package | Language | One call covers | Derivatives | Incoherent layers | GPU |
|---|---|---|---|---|---|
| [`tmm`](https://github.com/sbyrnes321/tmm) (Byrnes) | Python and NumPy | one wavelength, one angle, one polarization | none | yes | no |
| [`tmm_faster`](https://github.com/clembron/tmm_faster) | C++, called from Python | one stack over many wavelengths and angles, s and p | none | yes | no |
| [`tmm_fast`](https://github.com/MLResearchAtOSRAM/tmm_fast) | PyTorch | many stacks over many wavelengths and angles, one polarization | automatic, through PyTorch | no | yes |
| [`tmmax`](https://github.com/bahremsd/tmmax) | JAX | one stack over many wavelengths and angles, one polarization | automatic, through JAX | yes | yes |
| **tmmcore** | JavaScript, WebAssembly, Python, Rust and C | one stack over a wavelength grid, both polarizations or [one](api.md#rtaspectrumpolarized) | analytic: [in the thicknesses](api.md#thickness-derivatives) to second order, the [needle scan](api.md#needle-scan), and [GD, GDD and TOD](api.md#phase-gd-gdd-and-tod) with their thickness derivatives | [yes, for R, T and A](api.md#incoherent-layers) | no |

Byrnes' `tmm` also gives ellipsometric $\Psi$ and $\Delta$, the absorption in each layer and the field at any depth. `tmmax` ships a 35-material database, so it computes without being given $n$ and $k$. tmmcore gives the [monitoring curve](api.md#monitoring-and-deposition) of a coating as it is deposited, and the [examples](examples.md) show a coated plate and ellipsometry.

## How the timing was done

- **Builds.** Node 24.18.0, Rust 1.100.0 in release mode, Emscripten 5.0.7, CPython 3.14.6, and MSVC 14.51 for the library shared by Python and C. We used NumPy 2.4.6 for the beamsplitter and 2.5.1 for the 17 December measurements.
- **Other packages.** Byrnes’ `tmm` 0.2.0, `tmm_faster` 0.1.3, `tmm_fast` 0.2.1 with PyTorch 2.13.0 CPU and `tmmax` 1.1.4 with JAX 0.11.0.
- **Inputs.** Each driver reads the same precomputed wavelength and index arrays. `tmmax` takes material names, so we use alternating TiO₂ and SiO₂ at the matching layer counts, thicknesses and wavelengths. This includes interpolation, and its seven-layer case contains no silver. JAX uses its default precision. The driver waits for both polarizations to finish.
- **Calls.** JavaScript and WebAssembly run `rtaSpectrum`, Python and Rust run `rta_spectrum`, and C runs `tmm_rta_spectrum` with preallocated output buffers. Input objects are built before timing. Each public call includes its normal input conversion and output handling. Byrnes’ `coh_tmm` also returns amplitudes and fields.
- **Threads.** `TMMBENCH_THREADS=1` limits `tmm_faster` and PyTorch to one thread. With default settings PyTorch reported eight threads. On the 40-layer, 701-point case, `tmm_faster` used 13.2 seconds of CPU time per second of wall time. This ratio estimates concurrent work.
- **Timing for the 17 December build.** We ran the drivers in sequence and kept the fastest elapsed time after warm-up. Each single-stack case runs at least three times and for at least one second. Each batch runs at least twice and for at least half a second, except the slower Byrnes batches, timed once. The worker experiment uses medians as described above. System load affects the absolute times.

The [benchmark instructions](https://github.com/aai2k/tmmcore/blob/main/benchmarks/README.md#timing-tier) give the commands and the [benchmark directory](https://github.com/aai2k/tmmcore/tree/main/benchmarks) contains the raw measurements.
