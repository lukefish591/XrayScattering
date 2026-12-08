"""Refit a joint FePd GenX model in stages instead of all parameters at once.

The rocking-curve wiggles in the model come from the FePd thickness, and the
data has almost none, so a one-shot fit chases them (and pins the detector
resolution at its lower bound to keep them sharp). Here:

  1. specular only: layer thicknesses, densities, roughness, I0, resolution
  2. add the diffuse scans with the stack fixed, detector resolution fixed at
     --detres and eta_z fixed: fit the diffuse level and lateral parameters
  3. free the detector resolution (lower bound --detres-min) for a final polish

Run with GenX's Python:
  ~/Developer/genx/run-genx-python.sh tools/genx_staged_fit.py \
      data/genx/fepd_diffuse_MgO.hgx -o data/genx/fepd_staged_MgO.hgx
"""
import argparse
import sys
import time
from pathlib import Path

STACK = ["inst.setI0", "inst.setBeamw", "inst.setRes",
         "FeOx.setD", "FeOx.setDens", "FeOx.setSigma",
         "FePd.setD", "FePd.setDens", "FePd.setSigma", "Sub.setSigma"]
DIFFUSE = ["inst.setI0_offspec", "sample.setEta_x", "sample.setH", "cp.setBack",
           "FeOx.setSigma", "FePd.setSigma", "Sub.setSigma",
           "cp.setSub_int", "cp.setFepd_int", "cp.setFeox_int"]


def set_free(model, free, values=None, bounds=None):
    values, bounds = values or {}, bounds or {}
    for r in model.parameters.data:
        if not r[0].strip():
            continue
        r[2] = r[0] in free
        if r[0] in values:
            r[1] = values[r[0]]
        if r[0] in bounds:
            r[3], r[4] = bounds[r[0]]
        r[1] = min(max(r[1], r[3]), r[4])


def run(model, opt, gens, pop, label):
    opt.set_max_generations(gens)
    opt.set_use_max_generations(True)
    opt.set_pop_size(pop)
    opt.set_use_pop_mult(False)
    opt.set_use_start_guess(True)
    opt.set_use_boundaries(True)
    opt.set_use_parallel_processing(False)  # GenX workers fail silently here
    model.simulate()
    before, t0 = model.fom, time.time()
    opt.start_fit(model)
    while opt.is_running():
        time.sleep(0.5)
    model.parameters.set_value_pars(opt.best_vec)
    model.simulate()
    print(f"{label}: FOM {before:.5g} -> {model.fom:.5g} ({gens} gens, {(time.time() - t0) / 60:.1f} min)",
          flush=True)
    for r in model.parameters.data:
        if r[0].strip() and r[2]:
            edge = "  AT BOUND" if min(abs(r[1] - r[3]), abs(r[1] - r[4])) < 1e-3 * (r[4] - r[3]) else ""
            print(f"    {r[0]:<22} {r[1]:12.5g}  [{r[3]:.4g}, {r[4]:.4g}]{edge}", flush=True)


def main():
    sys.path.insert(0, str(Path(__import__("genx").__path__[0])))  # model scripts import "models.*"
    from genx import api

    ap = argparse.ArgumentParser()
    ap.add_argument("start", help="joint-fit .hgx to start from")
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--detres", type=float, default=0.02)
    ap.add_argument("--detres-min", type=float, default=0.01)
    ap.add_argument("--eta-z", type=float, default=1000.0)
    ap.add_argument("--gens", type=int, nargs=3, default=[150, 200, 100], metavar=("G1", "G2", "G3"))
    ap.add_argument("--pop", type=int, default=40)
    a = ap.parse_args()

    model, opt = api.load(a.start)
    diffuse_sets = [d for d in model.data if d.name != "true specular"]

    for d in diffuse_sets:
        d.use = False
    set_free(model, STACK)
    run(model, opt, a.gens[0], a.pop, "stage 1 (specular)")
    api.save(a.out.replace(".hgx", "_stage1.hgx"), model, opt)

    for d in diffuse_sets:
        d.use = True
    set_free(model, DIFFUSE, values={"inst.setDetres": a.detres, "sample.setEta_z": a.eta_z})
    run(model, opt, a.gens[1], a.pop, "stage 2 (diffuse, stack fixed)")
    api.save(a.out.replace(".hgx", "_stage2.hgx"), model, opt)

    set_free(model, DIFFUSE + ["inst.setDetres"], bounds={"inst.setDetres": (a.detres_min, 0.08)})
    run(model, opt, a.gens[2], a.pop, "stage 3 (free detector resolution)")
    api.save(a.out, model, opt)
    print("saved", a.out)


if __name__ == "__main__":
    main()
