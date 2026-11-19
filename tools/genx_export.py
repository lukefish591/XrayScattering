"""Export a fitted GenX model (.hgx / .gx) to a JSON fit snapshot for the web app.

Run this with GenX's own Python, not the app's venv (the app never imports GenX):

    ~/Developer/genx/run-genx-python.sh tools/genx_export.py FIT.hgx [-o data/genx/NAME.json]

GenX evaluates the model script itself, so derived parameters (UserVars, values set
inside Sim(), scattering-factor tables) come out exactly as in the fit. The snapshot
holds the resolved layer stack (top-down, with delta/beta at the fit's wavelength),
the interdiff lateral parameters, and every dataset with its measured data, GenX's
simulation and the instrument settings in force when GenX simulated it.

delta - i beta = r_e * dens * lambda^2 / (2 pi) * f, as in GenX's models/interdiff_ba.py.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

R_E = 2.8179403262e-5  # classical electron radius, Å
FORMAT = "genx-fit/1"

# Rough colours by element found in a layer's variable name (first match wins).
_COLOURS = [
    ("Pt", (0.70, 0.70, 0.72)), ("W", (0.45, 0.45, 0.55)), ("Mo", (0.55, 0.50, 0.65)),
    ("Au", (0.85, 0.70, 0.20)), ("Fe", (0.20, 0.55, 0.95)), ("Co", (0.25, 0.45, 0.85)),
    ("Ni", (0.35, 0.65, 0.75)), ("Al2O3", (0.45, 0.70, 0.45)), ("AlO", (0.45, 0.70, 0.45)),
    ("Al", (0.25, 0.55, 0.30)), ("SiO", (0.55, 0.45, 0.35)), ("Si", (0.50, 0.40, 0.30)),
]
_FALLBACK = [(0.80, 0.45, 0.25), (0.60, 0.35, 0.70), (0.30, 0.65, 0.60), (0.85, 0.65, 0.35)]


def _colour(name: str, i: int):
    for key, rgb in _COLOURS:
        if key in name:
            return list(rgb)
    return list(_FALLBACK[i % len(_FALLBACK)])


def _f(x):
    return None if x is None else float(x)


def _arr(x):
    return [float(v) for v in np.asarray(x, dtype=float).ravel()]


def _instrument_state(inst) -> dict:
    out = {}
    for key in ("I0", "Ibkg", "res", "resintrange", "respoints", "beamw", "samplelen", "detres", "wavelength"):
        if hasattr(inst, key):
            out[key] = _f(getattr(inst, key))
    for key in ("restype", "footype", "coords", "dettype"):
        if hasattr(inst, key):
            out[key] = str(getattr(inst, key))
    return out


def _to_two_theta(x, coords: str, lam: float):
    x = np.asarray(x, dtype=float)
    if "q" in coords.lower() and "θ" not in coords and "tth" not in coords.lower():
        return np.degrees(2 * np.arcsin(np.clip(x * lam / (4 * np.pi), -1, 1)))
    return x


def _layer_names(ns: dict, sample) -> list[str]:
    """Variable names of the resolved layers, substrate first, ambient last."""
    by_id = {id(v): k for k, v in ns.items() if type(v).__name__ == "Layer" and not k.startswith("_")}
    names = [by_id.get(id(sample.Substrate), "Substrate")]
    for stack in sample.Stacks:
        reps = int(round(float(getattr(stack, "Repetitions", 1))))
        for _ in range(reps):
            names += [by_id.get(id(l), "layer") for l in stack.Layers]
    names.append(by_id.get(id(sample.Ambient), "Ambient"))
    return names


def export(path: str) -> dict:
    from genx import api
    from genx.version import __version__ as genx_version

    model, _opt = api.load(path)
    model.simulate()  # first pass: sets values that Sim() derives (sigmai, densities)

    ns = model.script_module.__dict__
    sample, inst = ns["sample"], ns["inst"]

    # Second pass with Sim* wrapped, to record each dataset's geometry and instrument state.
    calls = []
    orig_spec, orig_off = sample.SimSpecular, getattr(sample, "SimOffSpecular", None)

    def spec(x, instrument, *a, **k):
        calls.append(dict(kind="specular", x=np.array(x, dtype=float), inst=_instrument_state(instrument)))
        return orig_spec(x, instrument, *a, **k)

    def off(tth, th, instrument, *a, **k):
        calls.append(dict(kind="offspec", tth=np.broadcast_to(np.asarray(tth, float), np.shape(th)).copy(),
                          th=np.array(th, dtype=float), inst=_instrument_state(instrument)))
        return orig_off(tth, th, instrument, *a, **k)

    sample.SimSpecular = spec
    if orig_off is not None:
        sample.SimOffSpecular = off
    try:
        model.simulate(compile=False)
    finally:
        sample.SimSpecular = orig_spec
        if orig_off is not None:
            sample.SimOffSpecular = orig_off

    if len(calls) != len(model.data):
        raise SystemExit(
            f"expected one Sim call per dataset, got {len(calls)} calls for {len(model.data)} datasets; "
            "this script layout is not supported yet"
        )

    lam = float(inst.wavelength)
    p = sample.resolveLayerParameters()
    dens = np.asarray(p.dens, dtype=float)
    f = np.asarray(p.f, dtype=complex)
    dib = R_E * dens * lam**2 / (2 * np.pi) * f
    d = np.asarray(p.d, dtype=float)
    sigma = np.asarray(p.sigma, dtype=float)
    sigmai = np.asarray(getattr(p, "sigmai", np.zeros_like(sigma)), dtype=float)
    sigmar = np.sqrt(np.maximum(sigma**2 - np.minimum(sigma, sigmai) ** 2, 0.0))

    names = _layer_names(ns, sample)
    if len(names) != len(d):
        names = ["Substrate"] + [f"Layer {i}" for i in range(1, len(d) - 1)] + ["Ambient"]

    def entry(i):
        return dict(name=names[i], d=float(d[i]), sigma=float(sigma[i]), sigma_i=float(sigmai[i]),
                    sigma_r=float(sigmar[i]), dens=float(dens[i]), delta=float(dib[i].real),
                    beta=float(-dib[i].imag), color=_colour(names[i], i))

    n = len(d)
    layers = [entry(i) for i in range(n - 2, 0, -1)]  # top-down, without ambient and substrate
    substrate = entry(0)
    ambient = entry(n - 1)

    datasets = []
    for k, (ds, call) in enumerate(zip(model.data, calls)):
        coords = call["inst"].get("coords", "2θ")
        item = dict(
            name=str(ds.name), kind=call["kind"], use=bool(ds.use), x=_arr(ds.x), y=_arr(ds.y),
            error=_arr(ds.error), y_sim=_arr(ds.y_sim) if ds.y_sim is not None and len(ds.y_sim) else None,
            instrument=call["inst"],
        )
        if call["kind"] == "specular":
            item["two_theta"] = _arr(_to_two_theta(call["x"], coords, lam))
        else:
            item["two_theta"] = _arr(call["tth"])
            item["theta"] = _arr(call["th"])
        datasets.append(item)

    pars = []
    for row in model.parameters.data:
        if row[0]:
            pars.append(dict(name=str(row[0]), value=float(row[1]), fit=bool(row[2]),
                             min=float(row[3]), max=float(row[4])))

    return dict(
        format=FORMAT,
        source=os.path.basename(path),
        genx_version=genx_version,
        model=str(getattr(model.script_module, "model", type(sample)).__name__),
        fom=dict(function=getattr(getattr(model, "fom_func", None), "__name__", ""),
                 value=_f(getattr(model, "fom", None))),
        wavelength=lam,
        hurst=_f(getattr(sample, "h", None)),
        eta_x=_f(getattr(sample, "eta_x", None)),
        eta_z=_f(getattr(sample, "eta_z", None)),
        layers=layers,
        substrate=substrate,
        ambient=ambient,
        parameters=pars,
        datasets=datasets,
    )


def default_output(src: str) -> Path:
    root = Path(__file__).resolve().parents[1]
    stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", Path(src).stem).strip("_") or "fit"
    return root / "data" / "genx" / f"{stem}.json"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("file", help="GenX model file (.hgx or .gx)")
    ap.add_argument("-o", "--output", help="output JSON (default: data/genx/<name>.json)")
    args = ap.parse_args(argv)

    snap = export(args.file)
    out = Path(args.output) if args.output else default_output(args.file)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(snap, indent=1))
    amb = snap["ambient"]
    if abs(amb["delta"]) > 1e-9 or abs(amb["beta"]) > 1e-9:
        print("warning: ambient is not vacuum; the app treats it as vacuum", file=sys.stderr)
    print(f"wrote {out} ({len(snap['layers'])} layers, {len(snap['datasets'])} datasets)")
    return out


if __name__ == "__main__":
    main()
