# Comparison with other packages

How long does it take to calculate a spectrum in each language? The tables below give wall time in **milliseconds** for the same wavelength band in s and p. Lower is faster. All measurements are on CPU.

We tested the **18 December 2026 source build** on Windows 11 with an AMD Ryzen 7 260 (8 cores, 16 hardware threads). The [kernel sources](https://github.com/aai2k/tmmcore/commit/c4f33232312bead1b80705a15fbf7a98d385d0c7) include the Rust and C changes for transparent films. The WebAssembly times use [the SIMD128 module](getting-started.md#turning-on-webassembly).

**Is Python tmmcore faster than `tmm_faster`?** On one thread, yes, for every spectrum and batch below. With its default threads, `tmm_faster` finished the [normal-incidence spectra](#speed-on-one-stack) and [128-stack batches](#speed-on-128-stacks) sooner. On the [transparent plate at 45°](#python-compared-with-tmm_faster), the packages took about the same time even though tmmcore used only one thread.

## A 50:50 beamsplitter at 45°

The [39-layer plate in TFStudio’s Coating Library](https://github.com/aai2k/TFStudio/blob/2b91e495c22010a84f63616b0c53d3cc215e6903/app/src/utils/coatingLibrary/builtin/beamsplittersAndPolarizers.ts#L279-L343) uses TiO₂, Al₂O₃ and MgF₂ on BK7. We calculated R, T and A for s and p at 1,001 wavelengths from 525 to 575 nm, with light incident from air. Each tmmcore call used one thread.

### Speedup over the released packages

| Implementation | Release | Release (ms) | Source (ms) | Speedup |
|---|---|---:|---:|---:|
| Rust | 0.2.0 | 1.765 | 0.904 | 1.95× |
| C | 0.6.0 | 4.677 | 1.008 | 4.65× |
| Python | 0.6.0 | 5.143 | 1.414 | 3.62× |
| WebAssembly | 0.6.0 | 5.087 | 1.480 | 3.48× |
| JavaScript | 0.6.0 | 83.754 | 56.152 | 1.51× |

The transparent films let the native kernels process four wavelengths together on this CPU. WebAssembly SIMD128 processes two. Plain JavaScript shares one phase calculation between s and p. The gain depends on the coating. Replacing TiO₂ with absorbing Ta₂O₅ in the same stack left the C and Python times within 5% of their previous values.

We sampled the built-in indices before timing, kept the BK7 extinction coefficient and passed layers in incident-first order. We warmed each build and alternated the order over ten pairs of batches. Times are medians per spectrum. Speedup is the median of the ten paired ratios. The [individual measurements](https://github.com/aai2k/tmmcore/blob/main/benchmarks/results_splitter.json) also include the same stack at normal incidence.

### Python compared with tmm_faster

On one thread tmmcore was **7.29× faster** on this plate. With the default thread count, `tmm_faster` came within 5% of tmmcore’s median time and the ranges overlapped.

We passed the [same plate and sampled indices](https://github.com/aai2k/tmmcore/blob/main/benchmarks/splitter.json) to both packages. We timed one library per process and let it exit before starting the next one so that idle OpenMP workers would not affect the other library. The last column gives the CPU seconds used per second of elapsed time in each run.

<!-- splitter-python -->

| Python package | Threads | Median (ms) | CPU time / wall time, runs 1 and 2 |
| --- | ---: | ---: | ---: |
| tmmcore | one | 1.423 | 1.0 / 1.0 |
| tmm_faster | one | 10.377 | 1.0 / 1.0 |
| tmm_faster | default | 1.486 | 14.9 / 14.3 |

<!-- /splitter-python -->

We timed five batches per process and repeated the experiment in reverse order. The table gives the median of ten times per spectrum. The largest difference between the two packages in R or T was 8.7e-15 across both polarizations. See the [measurements](https://github.com/aai2k/tmmcore/blob/main/benchmarks/results_splitter_python.json) and [benchmark instructions](https://github.com/aai2k/tmmcore/blob/main/benchmarks/README.md#a-transparent-plate-at-45).

## Speed on one stack

Each row covers 400 to 1100 nm at normal incidence. The 71-point grid steps by 10 nm and the 701-point grid by 1 nm. The four designs are a four-layer antireflection coating, a 21-layer mirror, seven layers including silver, and a 40-layer stack.

All four designs start with a film that has $k = 0.0005$. Even this small loss makes C, Python and WebAssembly use the general complex calculation from the first film. The transparent beamsplitter above shows the effect of processing several wavelengths together.

### tmmcore by language

One call per spectrum, one thread per call. At normal incidence the two polarizations have the same admittance. The kernel can reuse their common result. At an angle, both polarizations require separate work.

<!-- core-single -->

| Layers × points | JavaScript | WASM | Python | Rust | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 0.285 | 0.029 | 0.059 | 0.009 | 0.021 |
| 21 × 71 | 1.262 | 0.113 | 0.156 | 0.035 | 0.091 |
| 7 (Ag) × 71 | 0.458 | 0.044 | 0.076 | 0.014 | 0.033 |
| 40 × 71 | 2.307 | 0.207 | 0.266 | 0.063 | 0.170 |
| 4 × 701 | 3.017 | 0.246 | 0.259 | 0.083 | 0.198 |
| 21 × 701 | 13.83 | 1.102 | 1.039 | 0.314 | 0.912 |
| 7 (Ag) × 701 | 5.033 | 0.401 | 0.393 | 0.122 | 0.319 |
| 40 × 701 | 25.51 | 2.042 | 1.905 | 0.569 | 1.704 |

<!-- /core-single -->

### Python packages

In the two columns with paired timings, read **one thread / default threads**. tmmcore and Byrnes’ `tmm` use one thread per call. `tmmax` uses JAX defaults and its own material data.

On these eight spectra, tmmcore was 1.36–3.33× faster than single-threaded `tmm_faster`. With its default thread count, `tmm_faster` was 2.33–3.20× faster than tmmcore.

<!-- python-single -->

| Layers × points | tmmcore | tmm_faster | tmm_fast | Byrnes | tmmax |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 0.059 | 0.081 / 0.019 | 5.383 / 5.547 | 8.037 | 8.181 |
| 21 × 71 | 0.156 | 0.341 / 0.049 | 6.682 / 6.530 | 25.40 | 8.937 |
| 7 (Ag) × 71 | 0.076 | 0.126 / 0.024 | 5.663 / 5.720 | 11.34 | 8.439 |
| 40 × 71 | 0.266 | 0.634 / 0.083 | 7.662 / 8.251 | 45.62 | 9.848 |
| 4 × 701 | 0.259 | 0.759 / 0.111 | 22.41 / 24.81 | 81.49 | 10.11 |
| 21 × 701 | 1.039 | 3.412 / 0.388 | 27.51 / 35.50 | 256.8 | 18.86 |
| 7 (Ag) × 701 | 0.393 | 1.215 / 0.164 | 23.35 / 27.81 | 115.1 | 12.70 |
| 40 × 701 | 1.905 | 6.335 / 0.692 | 34.41 / 41.63 | 460.2 | 26.37 |

<!-- /python-single -->

## Speed on 128 stacks

Each batch uses the same 128 sets of thicknesses in every language, with a 10% standard deviation around the nominal thicknesses. The times cover the entire batch on the 71-point grid.

### tmmcore by language

<!-- core-batch -->

| Layers × points | JavaScript | WASM | Python | Rust | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 37.93 | 4.069 | 8.188 | 1.217 | 2.785 |
| 21 × 71 | 181.4 | 17.28 | 22.34 | 4.706 | 12.86 |
| 7 (Ag) × 71 | 60.44 | 6.545 | 10.59 | 1.846 | 4.628 |
| 40 × 71 | 332.0 | 31.72 | 38.18 | 8.721 | 24.03 |

<!-- /core-batch -->

### Python packages

`tmm_fast` takes all 128 stacks together, once per polarization. The other drivers loop over the stacks. Paired timings again show **one thread / default threads**. The batch test excludes `tmmax`.

<!-- python-batch -->

| Layers × points | tmmcore | tmm_faster | tmm_fast | Byrnes |
| --- | ---: | ---: | ---: | ---: |
| 4 × 71 | 8.188 | 10.82 / 2.465 | 28.59 / 20.14 | 1102.2 |
| 21 × 71 | 22.34 | 46.36 / 6.954 | 97.74 / 50.89 | 3568.3 |
| 7 (Ag) × 71 | 10.59 | 17.06 / 3.289 | 38.57 / 25.16 | 1513.5 |
| 40 × 71 | 38.18 | 85.54 / 11.88 | 191.4 / 97.11 | 6134.4 |

<!-- /python-batch -->

## Python workers

Start with one `rta_spectrum` call per stack. For short spectra, a plain loop can finish before a pool has dispatched the same work. For longer spectra, threads can overlap the C calls. Processes can also run the Python work in parallel, but copying large arrays between processes costs time.

At normal incidence we compared **warm pools** with a serial loop on 128 independent stacks. Each layer supplied separate NumPy arrays for `n` and `k`, the `separate` mode in `bench_python_workers.py`. The `process` runs use the same inputs. Each cell shows the median speedup in three paired trials on the same input. A value below 1 means the serial loop finished sooner. Threads take one task per stack. Processes receive one chunk per worker and keep the input arrays locally.

| Layers × points | 2 threads | 3 threads | 8 threads | 8 processes |
|---|---:|---:|---:|---:|
| 4 × 71 | 0.78× | 0.73× | 0.82× | 2.51× |
| 21 × 701 | 1.20× | 1.90× | 2.76× | 6.07× |

On the longer spectra the eight-thread trial took 142 ms in the serial loop and 52 ms in the pool. The eight-process trial took 182 ms in its serial loop and 30 ms in the pool. Each speedup uses the serial time from its own trial.

### Preparing the layer table

We also timed two ways of preparing sampled `n` and `k` arrays with the **same local C library**. The first converts each layer separately. The current source converts the layer table as a whole. Each time below is the median of three runs of 128 stacks at 30° on the machine above.

| Layers × wavelengths | Serial, per layer | Serial, whole table | 8 threads, per layer | 8 threads, whole table |
|---|---:|---:|---:|---:|
| 4 × 71 | 13.41 ms | 11.40 ms | 13.51 ms | 11.68 ms |
| 21 × 701 | 287.50 ms | 271.22 ms | 87.80 ms | 50.69 ms |

Eight threads gave a 5.35× speedup over the serial loop with whole-table conversion for the longer spectra. The short spectra still finished fastest in a serial loop.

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

- **Builds.** Node 24.18.0, Rust 1.100.0 in release mode, Emscripten 5.0.7, CPython 3.14.6, and MSVC 14.51 for the library shared by Python and C. We used NumPy 2.4.6 for the comparison with the released packages and 2.5.1 for the other measurements.
- **Other packages.** Byrnes’ `tmm` 0.2.0, `tmm_faster` 0.1.3, `tmm_fast` 0.2.1 with PyTorch 2.13.0 CPU and `tmmax` 1.1.4 with JAX 0.11.0.
- **Inputs.** Each driver reads the same precomputed wavelength and index arrays. `tmmax` takes material names, so we use alternating TiO₂ and SiO₂ at the matching layer counts, thicknesses and wavelengths. This includes interpolation, and its seven-layer case contains no silver. JAX uses its default precision. The driver waits for both polarizations to finish.
- **Calls.** JavaScript and WebAssembly run `rtaSpectrum`, Python and Rust run `rta_spectrum`, and C runs `tmm_rta_spectrum` with preallocated output buffers. Input objects are built before timing. Each public call includes its normal input conversion and output handling. Byrnes’ `coh_tmm` also returns amplitudes and fields.
- **Threads.** For the normal-incidence comparisons, `TMMBENCH_THREADS=1` limits `tmm_faster` and PyTorch to one thread. With default settings PyTorch reported eight threads. On the 40-layer, 701-point case, `tmm_faster` used 15.0 seconds of CPU time per second of wall time. This ratio estimates concurrent work.
- **Timing for the single-stack and 128-stack tables.** We ran the drivers in sequence and kept the fastest elapsed time after warm-up. Each single-stack case runs at least three times and for at least one second. Each batch runs at least twice and for at least half a second, except the slower Byrnes batches, timed once. The beamsplitter and worker experiments use medians as described above. System load affects the absolute times.

The [benchmark instructions](https://github.com/aai2k/tmmcore/blob/main/benchmarks/README.md#timing-tier) give the commands and the [benchmark directory](https://github.com/aai2k/tmmcore/tree/main/benchmarks) contains the raw measurements.
