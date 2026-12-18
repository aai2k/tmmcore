# Comparison with other packages

At normal incidence, tmmcore in Rust used one CPU thread and recorded the shortest time in all eight [single-stack tests](#speed-on-one-stack) and all four [128-stack tests](#speed-on-128-stacks). Each test covered both polarizations. The tables show elapsed time in **milliseconds**.

We tested the [18 December 2026 source build](https://github.com/aai2k/tmmcore/commit/9a435055427ab2efa23e7f2e3620a2d82e5f7801) on Windows 11 with an AMD Ryzen 7 260 (8 cores, 16 hardware threads). WebAssembly used [the SIMD128 module](getting-started.md#turning-on-webassembly).

**Which Python package finished first?** On one thread, tmmcore was faster than `tmm_faster` on all 11 spectra. With four or eight threads each, tmmcore led on all seven long spectra and `tmm_faster` led on all four short ones. With both packages at their defaults, `tmm_faster` used 16 threads and won all eight [normal-incidence tests](#python-packages) and all four [128-stack batches](#speed-on-128-stacks) using ordinary calls and fastest warm time. We did not test GPUs.

**Changing only the thicknesses?** In a separate [test of prepared spectra](#changing-only-the-thicknesses), one tmmcore thread finished ahead of the default `tmm_faster` on all four batches. This speedup applies to repeated trials with fixed optical data.

## Threads for one spectrum

The two times in each cell are **tmmcore / tmm_faster** in milliseconds. Each Python call computes both polarizations for one stack. The last column runs `tmm_faster` with its default settings. On this PC that used 16 threads, including the calling thread. tmmcore defaults to one. The [Python guide](python.md#threads-for-one-spectrum) shows how to set a limit per call.

<!-- splitter-python -->

| Layers × points | Angle | 1 thread | 4 threads | 8 threads | tmm_faster default |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 0° | 0.057 / 0.085 | 0.090 / 0.032 | 0.099 / 0.025 | 0.026 |
| 21 × 71 | 0° | 0.111 / 0.359 | 0.156 / 0.106 | 0.151 / 0.083 | 0.071 |
| 7 (Ag) × 71 | 0° | 0.067 / 0.135 | 0.101 / 0.046 | 0.109 / 0.036 | 0.036 |
| 40 × 71 | 0° | 0.170 / 0.668 | 0.211 / 0.196 | 0.205 / 0.145 | 0.137 |
| 4 × 701 | 0° | 0.166 / 0.805 | 0.164 / 0.244 | 0.156 / 0.206 | 0.187 |
| 21 × 701 | 0° | 0.506 / 3.503 | 0.345 / 0.985 | 0.326 / 0.743 | 0.679 |
| 7 (Ag) × 701 | 0° | 0.227 / 1.283 | 0.194 / 0.374 | 0.195 / 0.293 | 0.304 |
| 40 × 701 | 0° | 0.870 / 6.534 | 0.533 / 1.806 | 0.481 / 1.365 | 0.982 |
| 21 × 701 | 45° | 0.721 / 6.303 | 0.416 / 1.935 | 0.362 / 1.215 | 0.937 |
| 40 × 701 | 45° | 1.235 / 11.638 | 0.665 / 3.297 | 0.541 / 2.210 | 2.035 |
| 39 × 1001 | 45° | 1.277 / 10.340 | 0.735 / 2.991 | 0.573 / 2.056 | 1.495 |

<!-- /splitter-python -->

With four threads tmmcore was **1.49–4.96× faster** on 701- and 1,001-point grids. With eight it was **1.32–4.09× faster**. At both counts its largest lead was on the 40-layer absorbing stack at 45°. On 71-point grids the serial tmmcore call beat its own four- and eight-thread times.

The first call can cost more. With eight threads the first tmmcore spectrum on the 40-layer, 701-point grid took 1.12 ms at normal incidence. The warm median was 0.48 ms. On the four-layer, 71-point grid a fresh process took 0.38 ms for the first eight-thread call.

We used the same wavelength, thickness and sampled index arrays for both libraries. We timed one library and thread count per process, then repeated in reverse order. Each cell gives the median of ten warm batch averages, five per process. Letting each process exit kept idle OpenMP workers from influencing the next timings. The largest absolute difference in R or T was 9.5e-14 across all cases and both polarizations.

### C with prepared buffers

These measurements isolate the native calculation. Python calls `tmm_rta_spectrum_threaded` through ctypes with input and output buffers already allocated. The times include the ctypes call. The [C guide](c.md#threads-for-one-spectrum) explains the build flags and the return value.

<!-- threaded-c -->

| Layers × points | Angle | 1 thread | 4 threads | 8 threads |
| --- | ---: | ---: | ---: | ---: |
| 4 × 71 | 0° | 0.014 | 0.021 | 0.023 |
| 21 × 71 | 0° | 0.043 | 0.037 | 0.038 |
| 7 (Ag) × 71 | 0° | 0.019 | 0.024 | 0.027 |
| 40 × 71 | 0° | 0.074 | 0.053 | 0.052 |
| 4 × 701 | 0° | 0.109 | 0.059 | 0.056 |
| 21 × 701 | 0° | 0.397 | 0.166 | 0.134 |
| 7 (Ag) × 701 | 0° | 0.159 | 0.074 | 0.071 |
| 40 × 701 | 0° | 0.694 | 0.231 | 0.195 |
| 21 × 701 | 45° | 0.607 | 0.223 | 0.173 |
| 40 × 701 | 45° | 1.069 | 0.342 | 0.278 |
| 39 × 1001 | 45° | 1.062 | 0.338 | 0.284 |

<!-- /threaded-c -->

All six output arrays matched the serial Python results byte for byte. See the [samples](https://github.com/aai2k/tmmcore/blob/main/benchmarks/results_splitter_python.json) and [instructions](https://github.com/aai2k/tmmcore/blob/main/benchmarks/README.md#a-transparent-plate-at-45).

## A 50:50 beamsplitter at 45°

The [39-layer plate in TFStudio’s Coating Library](https://github.com/aai2k/TFStudio/blob/2b91e495c22010a84f63616b0c53d3cc215e6903/app/src/utils/coatingLibrary/builtin/beamsplittersAndPolarizers.ts#L279-L343) uses TiO₂, Al₂O₃ and MgF₂ on BK7. We calculated R, T and A for s and p at 1,001 wavelengths from 525 to 575 nm, with light incident from air. The release comparison uses one thread per call.

### Speedup over 0.6.0 and Rust 0.2.0

Each pair shows **previous release / new build** in milliseconds. The TiO₂ column uses the original design. The Ta₂O₅ column replaces TiO₂ with absorbing Ta₂O₅ and keeps all thicknesses fixed.

<!-- plate-release -->

| Implementation | Release | TiO₂ (ms) | Speedup | Ta₂O₅ (ms) | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rust | 0.2.0 | 1.789 / 0.927 | 1.88× | 1.849 / 1.154 | 1.60× |
| C | 0.6.0 | 4.733 / 1.095 | 4.33× | 6.096 / 1.550 | 3.88× |
| Python | 0.6.0 | 6.251 / 1.566 | 3.90× | 6.855 / 1.967 | 3.49× |
| WebAssembly | 0.6.0 | 5.060 / 1.516 | 3.39× | 7.240 / 3.155 | 2.30× |
| JavaScript | 0.6.0 | 82.951 / 10.631 | 7.78× | 84.504 / 12.817 | 6.65× |

<!-- /plate-release -->

The new C, Rust and WebAssembly kernels keep processing wavelengths together after the first absorbing film. Plain JavaScript reuses storage for complex numbers in the matrix product.

We sampled the built-in indices before timing, kept the BK7 extinction coefficient and passed layers in incident-first order. We warmed each build and alternated the order over ten pairs of batches. Times are medians per spectrum. Speedup is the median of the ten paired ratios. The [individual measurements](https://github.com/aai2k/tmmcore/blob/main/benchmarks/results_splitter.json) also include the same stack at normal incidence.

## Speed on one stack

Each row covers 400 to 1100 nm at normal incidence. The 71-point grid steps by 10 nm and the 701-point grid by 1 nm. The four designs are a four-layer antireflection coating, a 21-layer mirror, seven layers including silver, and a 40-layer stack.

All four designs start with a film that has $k = 0.0005$. The seven-layer design also contains silver. These timings include the complex matrix calculation from the first film.

### tmmcore by language

One call per spectrum, one thread per call. At normal incidence the two polarizations have the same admittance. The kernel can reuse their common result. At an angle, both polarizations require separate work.

<!-- core-single -->

| Layers × points | JavaScript | WASM | Python | Rust | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 0.113 | 0.020 | 0.053 | 0.009 | 0.012 |
| 21 × 71 | 0.300 | 0.072 | 0.105 | 0.034 | 0.039 |
| 7 (Ag) × 71 | 0.149 | 0.031 | 0.062 | 0.013 | 0.016 |
| 40 × 71 | 0.501 | 0.128 | 0.160 | 0.060 | 0.069 |
| 4 × 701 | 1.119 | 0.169 | 0.160 | 0.080 | 0.102 |
| 21 × 701 | 3.339 | 0.683 | 0.489 | 0.301 | 0.372 |
| 7 (Ag) × 701 | 1.406 | 0.265 | 0.217 | 0.119 | 0.150 |
| 40 × 701 | 5.815 | 1.284 | 0.843 | 0.538 | 0.666 |

<!-- /core-single -->

### Python packages

In the two columns with paired timings, read **one thread / default threads**. tmmcore and Byrnes’ `tmm` use one thread per call. `tmmax` uses JAX defaults and its own material data.

The [matched thread counts](#threads-for-one-spectrum) above use medians. These tables use the fastest warm time for each library.

<!-- python-single -->

| Layers × points | tmmcore | tmm_faster | tmm_fast | Byrnes | tmmax |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 0.053 | 0.080 / 0.018 | 5.377 / 5.442 | 8.107 | 8.248 |
| 21 × 71 | 0.105 | 0.339 / 0.048 | 6.560 / 6.449 | 25.74 | 9.110 |
| 7 (Ag) × 71 | 0.062 | 0.126 / 0.024 | 5.727 / 5.694 | 11.57 | 8.424 |
| 40 × 71 | 0.160 | 0.633 / 0.084 | 7.633 / 7.767 | 45.93 | 9.860 |
| 4 × 701 | 0.160 | 0.755 / 0.114 | 22.32 / 32.43 | 81.43 | 10.28 |
| 21 × 701 | 0.489 | 3.396 / 0.386 | 27.25 / 30.89 | 260.4 | 18.97 |
| 7 (Ag) × 701 | 0.217 | 1.214 / 0.164 | 23.09 / 27.25 | 113.9 | 12.94 |
| 40 × 701 | 0.843 | 6.338 / 0.631 | 35.76 / 35.02 | 459.9 | 26.11 |

<!-- /python-single -->

## Speed on 128 stacks

Each batch uses the same 128 sets of thicknesses in every language, with a 10% standard deviation around the nominal thicknesses. The times cover the entire batch on the 71-point grid.

### tmmcore by language

<!-- core-batch -->

| Layers × points | JavaScript | WASM | Python | Rust | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 15.84 | 2.904 | 8.185 | 1.156 | 1.494 |
| 21 × 71 | 43.40 | 10.27 | 14.76 | 4.581 | 5.188 |
| 7 (Ag) × 71 | 20.73 | 4.211 | 8.413 | 1.798 | 2.136 |
| 40 × 71 | 75.44 | 18.24 | 22.85 | 8.288 | 9.151 |

<!-- /core-batch -->

### Python packages

`tmm_fast` takes all 128 stacks together, once per polarization. The other drivers loop over the stacks. Paired timings again show **one thread / default threads**. The batch test excludes `tmmax`.

<!-- python-batch -->

| Layers × points | tmmcore | tmm_faster | tmm_fast | Byrnes |
| --- | ---: | ---: | ---: | ---: |
| 4 × 71 | 8.185 | 12.33 / 2.507 | 31.13 / 20.44 | 1637.5 |
| 21 × 71 | 14.76 | 46.06 / 6.817 | 99.43 / 54.72 | 4080.6 |
| 7 (Ag) × 71 | 8.413 | 16.96 / 3.276 | 39.74 / 24.58 | 1526.9 |
| 40 × 71 | 22.85 | 85.87 / 11.70 | 186.5 / 95.78 | 5991.2 |

<!-- /python-batch -->

### Changing only the thicknesses

For one spectrum, call `rta_spectrum`. In an optimization loop, [prepare the spectrum](api.md#trying-different-thicknesses) once and supply a vector of thicknesses at each step. This avoids checking the same wavelength and index arrays and copying them into the C layout 128 times.

We timed the same four batches at normal incidence using the [build with prepared spectra](https://github.com/aai2k/tmmcore/commit/2e036bbf6629513b79ef21953aa11a38e54d8e5e). **Ordinary** gives the time for 128 calls to `rta_spectrum` on one thread. The paired columns give **prepared tmmcore / tmm_faster** in milliseconds for the whole batch. The last column uses the default `tmm_faster` thread count.

<!-- prepared-batch -->

| Layers × points | Ordinary | 1 thread | 4 threads | 8 threads | tmm_faster default |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 × 71 | 7.505 | 2.476 / 10.999 | 3.962 / 3.981 | 4.143 / 3.199 | 3.297 |
| 21 × 71 | 14.694 | 6.408 / 46.539 | 5.958 / 14.255 | 6.162 / 10.542 | 9.034 |
| 7 (Ag) × 71 | 8.857 | 3.217 / 17.378 | 4.278 / 6.241 | 4.700 / 4.628 | 4.547 |
| 40 × 71 | 22.080 | 10.555 / 87.098 | 8.429 / 25.179 | 8.298 / 18.929 | 12.476 |

<!-- /prepared-batch -->

On one thread, preparation made tmmcore **2.09× to 3.03× faster** than ordinary calls. Extra threads helped most on the 40-layer design. On the four-layer design, even four threads took longer than one.

Each timed tmmcore batch in the paired columns includes creating and closing one prepared spectrum. We built the thickness vectors, the stack dictionaries for ordinary calls and the complex index matrix for `tmm_faster` before timing. Each loop kept all 128 results. We ran each configuration in a separate process, then repeated in reverse order. The table gives medians of ten warm batch averages.

All nine tmmcore outputs matched the ordinary calls bit for bit. R and T differed from `tmm_faster` by at most 5.48 × 10⁻¹⁴. See the [driver](https://github.com/aai2k/tmmcore/blob/main/benchmarks/bench_prepared.py) and [individual measurements](https://github.com/aai2k/tmmcore/blob/main/benchmarks/results_prepared.json).

## Python workers

Start with one `rta_spectrum` call per stack. For short spectra, a plain loop can finish before a pool has dispatched the same work. For longer spectra, threads can overlap the C calls. Processes can also run the Python work in parallel, but copying large arrays between processes costs time.

Each stack used one native thread. At normal incidence we compared **warm pools** with a serial loop on 128 independent stacks. Each layer supplied separate NumPy arrays for `n` and `k`, the `separate` mode in `bench_python_workers.py`. The `process` runs use the same inputs. Each cell shows the median speedup in three paired trials on the same input. A value below 1 means the serial loop finished sooner. Threads take one task per stack. Processes receive one chunk per worker and keep the input arrays locally.

| Layers × points | 2 threads | 3 threads | 8 threads | 8 processes |
|---|---:|---:|---:|---:|
| 4 × 71 | 0.59× | 0.53× | 0.58× | 3.08× |
| 21 × 701 | 0.95× | 1.55× | 1.70× | 5.15× |

On the longer spectra the eight-thread trial took 75 ms in the serial loop and 44 ms in the pool. The eight-process trial took 70 ms in its serial loop and 14 ms in the pool. Each speedup uses the serial time from its own trial.

### Preparing the layer table

We also timed two ways of preparing sampled `n` and `k` arrays with the **same local C library**. The first converts each layer separately. The current source converts the layer table as a whole. Each time below is the median of three runs of 128 stacks at 30° on the machine above.

| Layers × wavelengths | Serial, per layer | Serial, whole table | 8 threads, per layer | 8 threads, whole table |
|---|---:|---:|---:|---:|
| 4 × 71 | 9.96 ms | 8.37 ms | 12.74 ms | 13.84 ms |
| 21 × 701 | 107.09 ms | 96.19 ms | 79.23 ms | 34.83 ms |

Eight threads gave a 2.76× speedup over the serial loop with whole-table conversion for the longer spectra. The short spectra still finished fastest in a serial loop.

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

Both tmmcore and Byrnes' `tmm` give [reflection Ψ and Δ](api.md#ellipsometry). tmmcore also returns their analytic derivatives with respect to each film thickness. Byrnes' `tmm` gives the absorption in each layer and the field at any depth. `tmmax` ships a 35-material database. tmmcore also gives the [monitoring curve](api.md#monitoring-and-deposition) of a coating as it is deposited.

## How the timing was done

- **Builds.** Node 24.18.0, Rust 1.100.0 in release mode, Emscripten 5.0.7, CPython 3.14.6, and MSVC 14.51 for the library shared by Python and C. We used NumPy 2.4.6 for the comparison with the released packages and 2.5.1 for the other measurements.
- **Other packages.** Byrnes’ `tmm` 0.2.0, `tmm_faster` 0.1.3, `tmm_fast` 0.2.1 with PyTorch 2.13.0 CPU and `tmmax` 1.1.4 with JAX 0.11.0.
- **Inputs.** Each driver reads the same precomputed wavelength and index arrays. `tmmax` takes material names, so we use alternating TiO₂ and SiO₂ at the matching layer counts, thicknesses and wavelengths. This includes interpolation, and its seven-layer case contains no silver. JAX uses its default precision. The driver waits for both polarizations to finish.
- **Calls.** JavaScript and WebAssembly run `rtaSpectrum`, Python and Rust run `rta_spectrum`, and C runs `tmm_rta_spectrum` with preallocated output buffers. Input objects are built before timing. Each public call includes its normal input conversion and output handling. Byrnes’ `coh_tmm` also returns amplitudes and fields.
- **Threads.** For the normal-incidence comparisons, `TMMBENCH_THREADS=1` limits `tmm_faster` and PyTorch to one thread. With default settings PyTorch reported eight threads. For the separate thread-count comparison we set `OMP_NUM_THREADS` before importing `tmm_faster` and removed it for the default run. We checked the default using the OpenMP runtime and observed CPU time on 16 participating threads.
- **Timing for the single-stack and 128-stack tables.** We ran the drivers in sequence and kept the fastest elapsed time after warm-up. Each single-stack case runs at least three times and for at least one second. Each batch runs at least twice and for at least half a second, except the slower Byrnes batches, timed once. The beamsplitter, prepared spectrum and worker experiments use medians as described above. System load affects the absolute times.

The [benchmark instructions](https://github.com/aai2k/tmmcore/blob/main/benchmarks/README.md#timing-tier) give the commands and the [benchmark directory](https://github.com/aai2k/tmmcore/tree/main/benchmarks) contains the raw measurements.
