"""Compare the two Python calls on the same TFStudio plate in separate processes."""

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

HERE = Path(__file__).resolve().parent
MODES = ("tmmcore", "tmm_faster_one", "tmm_faster_default")


def calls():
    import tmm_faster
    import tmmcore

    plate = json.loads((HERE / "splitter.json").read_text(encoding="utf-8"))
    wavelengths = np.array(plate["wavelengths_nm"])
    angle = float(plate["angle_deg"])

    def medium(name):
        return {key: np.broadcast_to(val, wavelengths.shape).copy()
                for key, val in plate["materials"][name].items()}

    stack = {"incident": medium(plate["incident"]), "substrate": medium(plate["substrate"]),
             "layers": [dict(medium(name), d=d) for name, d in plate["layers"]]}
    media = [stack["incident"], *stack["layers"], stack["substrate"]]
    indices = np.column_stack([m["n"] + 1j * m["k"] for m in media])
    thickness = np.array([m.get("d", 0.0) for m in media])
    return (partial(tmmcore.rta_spectrum, stack, wavelengths, angle=angle),
            partial(tmm_faster.calc_coherent, indices, thickness, np.array([angle]), wavelengths))


def measure(mode):
    core, faster = calls()
    # Do not start the OpenMP pool before measuring the single-threaded kernel.
    timer = Timer(core if mode == "tmmcore" else faster)
    timer.timeit(1)
    count, _ = timer.autorange()
    cpu = time.process_time()
    seconds = timer.repeat(repeat=5, number=count)
    cpu = time.process_time() - cpu
    a, b = core(), faster()
    errors = [np.max(np.abs(a[key] - np.ravel(b[key[0] + "_" + key[1]])))
              for key in ("Rs", "Ts", "Rp", "Tp")]
    if not np.all(np.asarray(errors) <= 1e-12):
        raise ValueError(f"Different R or T on the 45 degree plate: {errors}")
    return {"calls_per_batch": count, "ms": [t * 1000 / count for t in seconds],
            "cpu_over_wall": cpu / sum(seconds), "max_abs_error": float(max(errors))}


def run(mode):
    env = os.environ.copy()
    if mode == "tmm_faster_one":
        env["OMP_NUM_THREADS"] = "1"
    else:
        env.pop("OMP_NUM_THREADS", None)
    return json.loads(subprocess.check_output([sys.executable, __file__, mode], env=env))


def main():
    # Exit each process before timing the next library. Idle OpenMP workers
    # can continue to consume CPU for a while after calc_coherent returns.
    results = {mode: [] for mode in MODES}
    for mode in (*MODES, *reversed(MODES)):
        results[mode].append(run(mode))
    for mode, runs in results.items():
        ms = median(value for row in runs for value in row["ms"])
        print(f"{mode:20} {ms:.3f} ms")
    versions = {name: version(name) for name in ("numpy", "tmmcore", "tmm_faster")}
    report = {"versions": versions, "results": results}
    (HERE / "results_splitter_python.json").write_text(json.dumps(report, indent=2) + "\n",
                                                       encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    elif len(sys.argv) == 2 and sys.argv[1] in MODES:
        print(json.dumps(measure(sys.argv[1])))
    else:
        raise SystemExit("Run python bench_splitter.py")
