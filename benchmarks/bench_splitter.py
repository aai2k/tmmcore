"""Time both Python APIs and the packed C kernel with controlled thread counts."""

import json
import os
import subprocess
import sys
import time
from functools import partial
from importlib.metadata import version
from pathlib import Path
from statistics import median
from timeit import Timer

import numpy as np
import tmmcore
from tmmcore._library import lib
from tmmcore._stack import address, grid_stack

from bench_c import QUANTITIES, stack_of

HERE = Path(__file__).resolve().parent
THREADS = (1, 4, 8)


def inputs():
    cases = json.loads((HERE / "cases.json").read_text(encoding="utf-8"))["cases"]
    for case in cases:
        if case["theta_deg"] != 0:
            continue
        wl = np.array(case["lambdas"])
        stack = stack_of(case)
        yield case["name"], stack, wl, 0.0
        if case["name"] in ("HR21/g701", "BIG40/g701"):
            yield case["name"] + "/45", stack, wl, 45.0

    plate = json.loads((HERE / "splitter.json").read_text(encoding="utf-8"))
    wavelengths = np.array(plate["wavelengths_nm"])
    angle = float(plate["angle_deg"])

    def medium(name):
        return {key: np.broadcast_to(val, wavelengths.shape).copy()
                for key, val in plate["materials"][name].items()}

    stack = {"incident": medium(plate["incident"]), "substrate": medium(plate["substrate"]),
             "layers": [dict(medium(name), d=d) for name, d in plate["layers"]]}
    yield "plate39/g1001/45", stack, wavelengths, angle


def measure(call):
    timer = Timer(call)
    first = timer.timeit(1)
    count = 1
    elapsed = timer.timeit(count)
    while elapsed < 0.008:
        count *= 2
        elapsed = timer.timeit(count)
    count = max(1, round(0.04 * count / elapsed))
    cpu = time.process_time()
    times = timer.repeat(repeat=5, number=count)
    cpu = time.process_time() - cpu
    return {"first_ms": first * 1000, "calls_per_batch": count,
            "ms": [t * 1000 / count for t in times], "cpu_over_wall": cpu / sum(times)}


def checked(call, actual, reference):
    result = measure(call)
    values = actual()
    for key in QUANTITIES:
        if values[key].tobytes() != reference[key].tobytes():
            raise ValueError(f"{key} differs from serial tmmcore")
    return result


def native(stack, wl, angle, threads, reference):
    # Keep all input and output buffers alive until the last timed call returns.
    n0, ns, table, thick = grid_stack(stack, len(wl))
    angles = np.array([angle])
    out = {key: np.empty(len(wl)) for key in QUANTITIES}
    call = partial(lib.tmm_rta_spectrum_threaded, address(wl), len(wl), address(angles), 1, -1,
                   address(n0), address(ns), address(table), address(thick), len(thick),
                   None, threads, *map(address, out.values()))
    result = checked(call, lambda: out, reference)
    result["ranges"] = call()
    if result["ranges"] != threads:
        raise ValueError(f"Requested {threads} ranges, got {result['ranges']}")
    return result


def compare(stack, wavelengths, angle, reference):
    import tmm_faster

    media = [stack["incident"], *stack["layers"], stack["substrate"]]
    indices = np.column_stack([m["n"] + 1j * m["k"] for m in media])
    thickness = np.array([m.get("d", 0.0) for m in media])
    call = partial(tmm_faster.calc_coherent, indices, thickness, np.array([angle]), wavelengths)
    result = measure(call)
    actual = call()
    errors = [np.max(np.abs(reference[key] - np.ravel(actual["_".join(key)])))
              for key in ("Rs", "Ts", "Rp", "Tp")]
    if not np.all(np.asarray(errors) <= 1e-12):
        raise ValueError(f"Different R or T: {errors}")
    result["max_abs_error"] = float(max(errors))
    return result


def worker(library, threads, reverse):
    rows = {}
    cases = list(inputs())
    # Alternate which grid starts a fresh process, including cold worker startup.
    if reverse:
        cases.insert(0, cases.pop(next(i for i, c in enumerate(cases) if c[0] == "BIG40/g701")))
    for name, stack, wl, angle in cases:
        call = partial(tmmcore.rta_spectrum, stack, wl, angle=angle)
        if library == "tmm_faster":
            rows[name] = compare(stack, wl, angle, call())
        elif library == "native":
            rows[name] = native(stack, wl, angle, threads, call())
        else:
            threaded = partial(call, threads=threads)
            rows[name] = checked(threaded, threaded, call())
    return rows


def run(library, threads, reverse, script=__file__):
    env = os.environ.copy()
    env.pop("OMP_NUM_THREADS", None)
    if library == "tmm_faster" and threads:
        env["OMP_NUM_THREADS"] = str(threads)
    command = [sys.executable, script, library, str(threads), str(int(reverse))]
    return json.loads(subprocess.check_output(command, env=env))


def main():
    if (os.cpu_count() or 0) < max(THREADS):
        raise SystemExit("The full 1/4/8-thread comparison requires at least eight logical CPUs.")
    # Exit each process before timing the next library. Idle OpenMP workers
    # can continue to consume CPU for a while after calc_coherent returns.
    modes = [(lib, n) for n in THREADS for lib in ("tmmcore", "tmm_faster", "native")]
    modes.append(("tmm_faster", 0))
    results = {}
    for reverse in (False, True):
        for library, threads in (reversed(modes) if reverse else modes):
            name = f"{library}_{threads or 'default'}"
            rows = run(library, threads, reverse)
            results.setdefault(name, []).append(rows)
            print(f"{name:20} 40 layers, 701 points: {median(rows['BIG40/g701']['ms']):.3f} ms",
                  flush=True)
    versions = {name: version(name) for name in ("numpy", "tmmcore", "tmm_faster")}
    report = {"versions": versions, "logical_cpus": os.cpu_count(), "results": results}
    (HERE / "results_splitter_python.json").write_text(json.dumps(report, indent=2) + "\n",
                                                       encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    elif len(sys.argv) == 4:
        print(json.dumps(worker(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))))
    else:
        raise SystemExit("Run python bench_splitter.py")
