"""Time the checkout's Rust rta_spectrum at normal incidence, s and p together.

    python bench_rust.py            # validate and write results_rust.json
    python bench_rust.py --check    # validate without timing or writing a file
"""

import argparse
import json
import subprocess
import tomllib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NBATCH = 128


def inputs():
    cases = json.loads((HERE / "cases.json").read_text(encoding="utf-8"))["cases"]
    cases = [case for case in cases if case["theta_deg"] == 0]
    for case in cases:
        case["batch"] = []
        if case["name"].endswith("g71"):
            # Reset the seed for each case, exactly as in bench_fast.py.
            rng = np.random.default_rng(0)
            thick = np.asarray(case["thick"], dtype=np.float64)
            jitter = rng.standard_normal((NBATCH, len(thick)))
            case["batch"] = (thick[None, :] * (1 + 0.1 * jitter)).tolist()
    return cases


def check(case, row, reference):
    name = case["name"]
    n_lam = len(case["lambdas"])
    errors = []
    for key in ("Rs", "Ts", "Rp", "Tp"):
        got = np.array(row.pop(key), dtype=np.float64)
        want = np.array(reference[name][key], dtype=np.float64)
        if got.shape != (n_lam,) or want.shape != got.shape:
            raise SystemExit(f"{name} {key} has the wrong grid length")
        error = float(np.max(np.abs(got - want)))
        if not error <= 1e-12:
            raise SystemExit(f"{name} {key} differs from Byrnes by {error:.3e}")
        errors.append(error)
    return {"name": name, "nLayers": case["nLayers"], "nLam": n_lam,
            "max_abs_error": max(errors), **row}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check the outputs without timing")
    args = parser.parse_args()
    cases = inputs()
    command = ["cargo", "run", "--release", "--quiet", "--manifest-path", "rust/Cargo.toml"]
    if args.check:
        command.extend(["--", "--check"])
    run = subprocess.run(command, cwd=HERE, input=json.dumps(cases), stdout=subprocess.PIPE,
                         text=True, check=True)
    reference = json.loads((HERE / "reference_byrnes.json").read_text(encoding="utf-8"))["cases"]
    results = [check(case, row, reference)
               for case, row in zip(cases, json.loads(run.stdout), strict=True)]
    worst = max(r["max_abs_error"] for r in results)
    print(f"{len(results)} spectra checked against Byrnes, max absolute R and T error {worst:.3e}")
    if args.check:
        return

    print(f"{'case':13s} {'one stack (ms)':>15s} {f'{NBATCH} stacks (ms)':>16s}")
    for row in results:
        batch = f"{row['batch_s'] * 1e3:16.3f}" if "batch_s" in row else ""
        print(f"{row['name']:13s} {row['single_s'] * 1e3:15.4f} {batch}")
    manifest = tomllib.loads((HERE.parent / "rust/Cargo.toml").read_text(encoding="utf-8"))
    versions = {"rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(),
                "tmmcore": manifest["package"]["version"], "numpy": np.__version__}
    out = {"impl": "tmmcore-rust", "nbatch": NBATCH, "versions": versions, "results": results}
    (HERE / "results_rust.json").write_text(json.dumps(out), encoding="utf-8")
    print("wrote results_rust.json")


if __name__ == "__main__":
    main()
