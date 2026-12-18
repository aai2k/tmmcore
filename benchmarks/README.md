# Running the benchmarks

The accuracy checks use committed reference data. The timing scripts run each package locally.

| | Command | Needs |
|---|---|---|
| **Accuracy** | `npm run compare` | Node only |
| **Timing** | see [below](#timing-tier) | A ~1.3 GB Python environment |

See the documentation for [accuracy checks](../docs/validation.md) and [package comparison](../docs/comparison.md). `summarize.mjs` reads the saved results. Run it with `--check` to check the tables in the documentation.

## The shared input set

`gen_cases.py` precomputes the wavelength grid, per-layer complex indices and thicknesses into `cases.json`, which every driver reads. The tmmcore calls include their usual argument conversion and result handling. Material lookup is outside the timer.

Indices use ñ = n + ik with k ≥ 0, the convention tmmcore and Byrnes share, so values transfer verbatim with no conjugation and there is no material-data confound.

Cases are 4-, 7-, 21- and 40-layer stacks (the 7-layer contains absorbing silver) on two grids: 400-1100 nm at 10 nm (71 points) and at 1 nm (701 points), at normal incidence. The coarse grid runs again at 30° and 60°, where s and p part.

Adding a case is a pull request against `gen_cases.py`.

## Accuracy tier

```bash
npm run compare
```

Feeds `cases.json` to tmmcore's JavaScript and WebAssembly paths and diffs against `reference_byrnes.json`, output committed from Byrnes' `tmm`, so no Python is needed. R and T come from `rta()`, the complex reflection coefficient from `phase()`. Exits non-zero if either disagrees by more than 1e-12.

r_s is compared as it stands and r_p with its sign reversed, for the reason the [conventions](../docs/getting-started.md#conventions) give.

For stacks with incoherent layers, JavaScript and WebAssembly compare R and T from `rta()` against Byrnes' `inc_tmm` with the same absolute tolerance. The [shared cases](../rust/tests/data/incoherent.json) include both polarizations for bare and coated plates, absorption in films and glass, adjacent slabs and slabs separated by coherent films. The Rust and Python tests read the same file.

Run these commands from `benchmarks/` to regenerate the reference files.

```bash
python -m venv .venv
.venv/Scripts/python -m pip install tmm==0.2.0 numpy
.venv/Scripts/python gen_cases.py       # regenerate the shared inputs
.venv/Scripts/python gen_reference.py   # runs Byrnes, writes reference_byrnes.json
.venv/Scripts/python gen_incoherent.py  # writes ../rust/tests/data/incoherent.json
```

Run `compare_tmm_faster.py` in the [timing environment](#timing-tier) to check `tmm_faster` with the same reference file.

## Timing tier

Run in `benchmarks/` with Python 3.11 or newer, Node, a C compiler and Rust 1.87 or newer. Install the local wheel so Python and C use the code being measured. The JS batch driver reads the thicknesses prepared by `bench_c.py`. Run the drivers in sequence.

```bash
python -m venv .venv
.venv/Scripts/python -m pip install tmm numpy tmmax tmm-faster ../python
.venv/Scripts/python -m pip install torch --index-url https://download.pytorch.org/whl/cpu
.venv/Scripts/python -m pip install tmm-fast

.venv/Scripts/python gen_cases.py                        # shared inputs
.venv/Scripts/python bench_py.py                         # Byrnes    -> results_py.json
TMMBENCH_THREADS=1 .venv/Scripts/python bench_fast.py    # fast libs -> results_fast_t1.json
.venv/Scripts/python bench_fast.py                       # default threads -> results_fast.json
.venv/Scripts/python bench_c.py                          # results_c.json and build/batches.json
.venv/Scripts/python bench_rust.py                       # results_rust.json
node bench_js.mjs                                        # results_js.json
node bench_js_batch.mjs                                  # results_js_batch.json
.venv/Scripts/python bench_splitter.py                   # results_splitter_python.json
.venv/Scripts/python bench_prepared.py                   # results_prepared.json
node summarize.mjs --write                               # update the comparison page
node summarize.mjs --check                               # check the generated tables
.venv/Scripts/python probe_threads.py                    # cpu/wall of tmm_faster
.venv/Scripts/python overhead_py.py                      # cost of the Python driver loop
.venv/Scripts/python compare_tmm_faster.py               # tmm_faster against Byrnes, no timing
```

On PowerShell set the thread pin with `$env:TMMBENCH_THREADS="1"` beforehand, and remove it with `Remove-Item Env:TMMBENCH_THREADS` before the default-thread run.

`bench_js*.mjs` time the prebuilt `src/wasm/tmm_kernel_simd.wasm` and require SIMD128 support. `bench_c.py` builds `bench_c.c` with `gcc`, or with the compiler `CC` names. On Windows the gcc of MSYS2's ucrt64 works.

Timing is best-of-N with both a repetition floor and a wall-time floor per case. One "spectrum" is every wavelength on the grid for **both** polarizations, the unit an optimizer evaluates thousands of times per design.

Run the drivers in one session. Report the date, platform, compiler and package versions, thread counts and worker timings on the comparison page. `--write` updates the marked tables only.

### A transparent plate at 45°

In the four standard stacks the first film has `k = 0.0005`. For a transparent coating, run `bench_splitter.py`. The [TFStudio plate](https://github.com/aai2k/TFStudio/blob/2b91e495c22010a84f63616b0c53d3cc215e6903/app/src/utils/coatingLibrary/builtin/beamsplittersAndPolarizers.ts#L279-L343) and its sampled indices are in `splitter.json`. The layers are [material, thickness in nm] pairs, starting on the incident side. The wavelength array is in nm. For each material, a scalar applies to all wavelengths. The Ta₂O₅ samples are for the absorbing control in `results_splitter.json`.

`bench_splitter.py` times all eight normal-incidence spectra, the 21- and 40-layer stacks at 45° with 701 wavelengths, and the plate. The full comparison needs at least eight logical CPUs and a local wheel built with native threads. It checks the number of ranges used by the C call. For a manually built POSIX library use `-DTMM_USE_PTHREADS -pthread`.

The script launches a process per library and thread count, first in forward and then reverse order. It runs both Python packages at 1, 4 and 8 threads and also runs `tmm_faster` with `OMP_NUM_THREADS` unset. A third set of measurements calls the wheel's C function through ctypes with prepared arrays and reusable output buffers. Each process records the first call per case, then times five warm batches. Only the first case per process includes initial worker startup. The first run starts with 4 × 71 and the second with 40 × 701.

The comparison reports the median of ten batch averages in milliseconds per spectrum. The script compares both polarizations against serial tmmcore, checking all six tmmcore arrays byte for byte and `tmm_faster` R and T to within 1e-12. The other timing drivers above report the fastest time.

### Threading

`TMMBENCH_THREADS=1` sets the thread count for `tmm_faster` and `tmm_fast`. It leaves JAX unchanged. Run without the variable for the default thread counts. `probe_threads.py` measures CPU time divided by wall time.

To run the Python worker benchmark with the checkout's native library, install `../python` in the benchmark environment. Run `bench_python_workers.py` for serial, thread and process timings, or add `--compare-layers` to isolate the conversion of the layer table.

## Files

| File | Role |
|---|---|
| `compare.mjs` | Accuracy tier, Node only |
| `compare_tmm_faster.py` | `tmm_faster` against `reference_byrnes.json`, in the timing tier's Python |
| `reference_byrnes.json` | Committed reference spectra |
| `gen_reference.py` | Runs Byrnes on `cases.json`, writes `reference_byrnes.json` |
| `gen_incoherent.py` | Generates the stacks with incoherent layers and their `inc_tmm` results |
| `gen_cases.py` | Emits `cases.json`, the shared input set |
| `bench_py.py` | Byrnes timing and reference spectra |
| `bench_fast.py` | `tmm_faster` / tmmcore wheel / `tmm_fast` / `tmmax`, single and batch |
| `bench_js.mjs` | tmmcore JS and WASM, single stack, plus agreement check |
| `bench_js_batch.mjs` | tmmcore JS and WASM, 128-stack batch |
| `bench_splitter.py` | Threads for one spectrum in C and Python, including the 39-layer plate at 45° |
| `bench_prepared.py` | Python thickness trials on the same 128 stacks, including setup and cleanup once per batch |
| `bench_c.c` | The tmmcore wheel's library timed from C, single stack and batch |
| `bench_c.py` | Builds and runs `bench_c.c`, checks its outputs against the wheel, writes `results_c.json` |
| `bench_rust.py` and `rust/main.rs` | Time the local Rust crate in release mode. `--check` runs only the reference checks and warm-up. |
| `summarize.mjs` | Formats, writes or checks the measurement tables in `docs/comparison.md` |
| `overhead_py.py` | Control: the Python driver's own cost |
| `probe_apis.py` | Pins down each library's index and thickness conventions |
| `bench_python_workers.py` | Times Python workers and the conversion of a sampled layer table |
| `probe_threads.py` | Measures cpu/wall to detect multithreading |
