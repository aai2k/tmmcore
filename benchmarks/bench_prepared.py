"""Time 128 thickness trials, including preparation once per batch."""

import json
import os
import sys
from importlib.metadata import version
from statistics import median

import numpy as np
import tmmcore

from bench_c import NBATCH, batch_thicknesses
from bench_splitter import HERE, THREADS, inputs, measure, run


def faster_batch(stack, wavelengths, angle, trials):
    import tmm_faster

    media = [stack["incident"], *stack["layers"], stack["substrate"]]
    indices = np.column_stack([m["n"] + 1j * m["k"] for m in media])
    angles = np.array([angle])
    padded = np.pad(trials, ((0, 0), (1, 1)))

    def evaluate():
        return [tmm_faster.calc_coherent(indices, row, angles, wavelengths) for row in padded]

    return evaluate


def check_batch(results, reference, faster):
    errors = []
    for got, want in zip(results, reference, strict=True):
        if faster:
            for channel in ("R", "T"):
                for pol in ("s", "p", ""):
                    actual = got[channel + "_" + (pol or "avg")].ravel()
                    errors.append(np.max(np.abs(actual - want[channel + pol])))
        elif got.keys() != want.keys() or any(got[k].tobytes() != want[k].tobytes() for k in want):
            raise ValueError("Spectrum differs from the ordinary one-thread call")
    if not np.all(np.asarray(errors) <= 1e-12):
        raise ValueError("R or T differs by more than 1e-12")
    return float(max(errors, default=0))


def trial_batch(stack, wl, angle, library, threads):
    layers = stack["layers"]
    trials = batch_thicknesses(np.array([layer["d"] for layer in layers]))
    stacks = [{**stack, "layers": [dict(m, d=float(d)) for m, d in zip(layers, row, strict=True)]}
              for row in trials]

    def ordinary():
        return [tmmcore.rta_spectrum(s, wl, angle=angle) for s in stacks]

    def prepared():
        with tmmcore.prepare_rta_spectrum(stack, wl, angle=angle) as band:
            return [band.evaluate(row, threads=threads) for row in trials]

    faster = library == "tmm_faster"
    call = (faster_batch(stack, wl, angle, trials) if faster
            else {"ordinary": ordinary, "prepared": prepared}[library])
    reference = ordinary()
    result = measure(call)
    result["max_abs_error"] = check_batch(call(), reference, faster)
    return result


def worker(library, threads, reverse):
    cases = [case for case in inputs() if len(case[2]) == 71]
    return {name: trial_batch(stack, wl, angle, library, threads)
            for name, stack, wl, angle in (reversed(cases) if reverse else cases)}


def main():
    modes = [("ordinary", 1), *[("prepared", n) for n in THREADS],
             *[("tmm_faster", n) for n in (*THREADS, 0)]]
    results = {}
    for reverse in (False, True):
        for library, threads in (reversed(modes) if reverse else modes):
            name = f"{library}_{threads or 'default'}"
            rows = run(library, threads, reverse, script=__file__)
            results.setdefault(name, []).append(rows)
            print(name, {k: round(median(v["ms"]), 3) for k, v in rows.items()}, flush=True)
    versions = {name: version(name) for name in ("numpy", "tmmcore", "tmm_faster")}
    report = {"versions": versions, "logical_cpus": os.cpu_count(), "nbatch": NBATCH, "results": results}
    (HERE / "results_prepared.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    else:
        print(json.dumps(worker(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))))
