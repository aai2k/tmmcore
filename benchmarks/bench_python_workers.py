"""Time 128 independent rta_spectrum calls on warm Python workers.

Workers have the stacks locally. Each timed task returns one float. The
untimed check compares full spectra. Packed timings and --compare-layers
use private helpers, so install the corresponding wheel before running.
"""

import argparse
import json
import multiprocessing
import platform
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from functools import partial
from importlib.metadata import version
from pathlib import Path
from statistics import median
from time import perf_counter
from unittest.mock import patch

import numpy as np
import tmmcore
from tmmcore import _stack
from tmmcore._library import lib
from tmmcore._stack import address, grid_stack

COUNT = 128
WORKERS = (1, 2, 3, 8)
REPS = 3


def medium(pairs, mode):
    n, k = pairs.T
    if mode == "complex":
        return {"n": n + 1j * k}
    return {"n": n.copy(), "k": k.copy()}


def prepare(case, mode, ready=None):
    """Build the same population as bench_fast.py once per process."""
    global inputs, wavelengths, evaluate
    wavelengths = np.array(case["lambdas"])
    n0, ns = np.array(case["n0"]), np.array(case["ns"])
    indices = np.array(case["layerNK"])
    rng = np.random.default_rng(0)
    jitter = rng.standard_normal((COUNT, case["nLayers"]))
    inputs = []
    for row in np.array(case["thick"]) * (1 + 0.1 * jitter):
        layers = [{**medium(nk, mode), "d": float(d)} for nk, d in zip(indices, row)]
        stack = {"incident": medium(n0, mode), "substrate": medium(ns, mode), "layers": layers}
        inputs.append(grid_stack(stack, len(wavelengths)) if mode == "packed" else stack)
    evaluate = packed_spectrum if mode == "packed" else tmmcore.rta_spectrum
    if mode == "layers":
        evaluate = partial(tmmcore.rta_spectrum, angle=30)
    if ready is not None:
        ready.wait(timeout=60)


def packed_spectrum(packed, lam):
    """Diagnostic only. Skip input conversion, keep output allocation and the s/p mean."""
    n0, ns, table, thick = packed
    angles = np.array([0.0])
    outs = [np.empty(len(lam)) for _ in range(6)]
    lib.tmm_rta_spectrum(address(lam), len(lam), address(angles), 1, address(n0), address(ns),
                         address(table), address(thick), len(thick), *map(address, outs))
    both = dict(zip(("Rs", "Ts", "As", "Rp", "Tp", "Ap"), outs))
    return {**both, **{q: (both[q + "s"] + both[q + "p"]) / 2 for q in "RTA"}}


def spectrum(i):
    return evaluate(inputs[i], wavelengths)


def sample(i):
    return float(spectrum(i)["Rs"][0])


def check(results, reference):
    for i, (actual, expected) in enumerate(zip(results, reference, strict=True)):
        if actual.keys() != expected.keys():
            raise AssertionError(f"stack {i}: different outputs")
        for key in expected:
            if actual[key].tobytes() != expected[key].tobytes():
                raise AssertionError(f"stack {i}: {key} differs from serial")


def elapsed(run):
    start = perf_counter()
    list(run(sample, range(COUNT)))
    return (perf_counter() - start) * 1000


def benchmark(case, mode, reference):
    prepare(case, mode)
    check(map(spectrum, range(COUNT)), reference)
    for workers in WORKERS:
        if mode == "process":
            ready = multiprocessing.Barrier(workers)
            pool = ProcessPoolExecutor(workers, initializer=prepare, initargs=(case, mode, ready))
            chunk = (COUNT + workers - 1) // workers
        else:
            pool = ThreadPoolExecutor(workers)
            chunk = 1
        with pool:
            def parallel(fn, jobs):
                return pool.map(fn, jobs, chunksize=chunk)

            check(parallel(spectrum, range(COUNT)), reference)
            pairs = [(elapsed(map), elapsed(parallel)) for _ in range(REPS)]
        # Keep serial and parallel timings together when CPU clocks change.
        serial, ms = sorted(pairs, key=lambda p: p[0] / p[1])[REPS // 2]
        print(f"{mode:10} {workers:2}   {serial:7.2f} ms serial   "
              f"{ms:7.2f} ms pool   {serial / ms:.2f}x", flush=True)


def compare_layers(case):
    """Keep the same C library, changing only how Python prepares the layer table."""
    def per_layer(layers, n_lam):
        indices = [_stack._index(n, k, n_lam, where) for where, n, k in layers]
        return np.array(indices, dtype=np.complex128)

    prepare(case, "layers")
    with patch.object(_stack, "_grid_layers", per_layer):
        reference = list(map(spectrum, range(COUNT)))
    pairs = []
    with ThreadPoolExecutor(8) as pool:
        check(pool.map(spectrum, range(COUNT)), reference)
        for _ in range(REPS):
            with patch.object(_stack, "_grid_layers", per_layer):
                serial, threaded = elapsed(map), elapsed(pool.map)
            pairs.append((serial, elapsed(map), threaded, elapsed(pool.map)))
    a, b, c, d = map(median, zip(*pairs))
    print(f"per layer / whole table, ms: serial {a:.2f} / {b:.2f}, 8 threads {c:.2f} / {d:.2f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-layers", action="store_true",
                        help="compare per-layer and whole-table conversion at 30 degrees")
    args = parser.parse_args()
    print(f"Python {platform.python_version()}, NumPy {np.__version__}, tmmcore {version('tmmcore')}")
    print(f"{COUNT} stacks per batch, {REPS} pairs, one task per stack on threads")
    if not args.compare_layers:
        print("Normal incidence, median speedup, one chunk per worker on processes")
    else:
        print("30 degrees, median times")
    cases = json.loads(Path(__file__).with_name("cases.json").read_text())["cases"]
    for case in cases:
        if case["name"] in ("AR4/g71", "HR21/g701"):
            print(case["name"])
            if args.compare_layers:
                compare_layers(case)
                continue
            prepare(case, "separate")
            reference = list(map(spectrum, range(COUNT)))
            for mode in ("separate", "complex", "packed", "process"):
                benchmark(case, mode, reference)
