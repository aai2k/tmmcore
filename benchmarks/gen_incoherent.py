"""Generate the shared R and T cases with Steven Byrnes' tmm 0.2.0.

See Byrnes, arXiv:1603.02720, p. 12, Eqs. 25-30 and Macleod, Thin-Film
Optical Filters, 5th ed., pp. 60-63, Eqs. 2.165 and 2.168-2.169.
Wavelengths in vacuum and thicknesses are in nm. Angles are in degrees
from the normal in the incident medium. Both libraries use n + ik.

    python gen_incoherent.py
"""

import json
from math import inf, radians
from pathlib import Path

import tmm


def layer(n, d, k=0.0, *, incoherent=False):
    return {"n": n, "k": k, "d": d, "incoherent": incoherent}


def cases(name, layers, wavelength, angles, media=(1.0, 1.0)):
    incident, substrate = media
    stack = {"incident": incident, "substrate": substrate, "layers": layers}
    indices = [incident] + [complex(film["n"], film["k"]) for film in layers] + [substrate]
    thicknesses = [inf] + [film["d"] for film in layers] + [inf]
    coherence = ["i"] + ["i" if film["incoherent"] else "c" for film in layers] + ["i"]
    for angle in angles:
        for pol in ("s", "p"):
            result = tmm.inc_tmm(pol, indices, thicknesses, coherence, radians(angle), wavelength)
            yield {
                "name": f"{name} {angle:g} deg {pol}",
                "stack": stack, "wavelength": wavelength, "angle": angle, "pol": pol,
                "R": float(result["R"]), "T": float(result["T"]),
            }


def references():
    glass = layer(1.52, 1e6, incoherent=True)
    tinted = layer(1.61, 8e5, 4e-5, incoherent=True)
    yield from cases("bare glass", [glass], 550.0, [0.0, 45.0])
    yield from cases("coated glass", [
        layer(1.38, 98.0), layer(2.12, 72.0), glass,
        layer(2.28, 54.0), layer(1.46, 81.0),
    ], 550.0, [0.0, 45.0, 67.0])
    yield from cases("absorbing glass", [tinted], 632.8, [0.0, 60.0])
    yield from cases("silver on absorbing glass", [
        layer(1.46, 70.0), layer(0.14, 14.0, 3.98), tinted,
        layer(2.23, 67.0), layer(1.38, 112.0),
    ], 632.8, [0.0, 45.0], media=(1.0, 1.33))
    yield from cases("adjacent slabs", [glass, tinted], 590.0, [30.0, 65.0])
    yield from cases("films between slabs", [
        layer(1.38, 90.0), tinted, layer(2.35, 54.0), layer(1.46, 120.0),
        layer(1.72, 1.5e6, 8e-6, incoherent=True), layer(1.45, 93.0),
    ], 530.0, [0.0, 42.0], media=(1.33, 1.0))
    yield from cases("silicon window", [
        layer(3.48, 5e5, 1e-8, incoherent=True),
    ], 1550.0, [70.0])


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "rust/tests/data/incoherent.json"
    rows = [json.dumps(case, allow_nan=False) for case in references()]
    path.write_text("[\n" + ",\n".join(rows) + "\n]\n", encoding="utf-8")
    print(f"wrote {path.name}: {len(rows)} cases")
