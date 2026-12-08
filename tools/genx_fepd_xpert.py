"""Build (and optionally fit) a GenX interdiff model of the FePd X'Pert scans.

Run with GenX's own Python, from this folder:

    ~/Developer/genx/run-genx-python.sh tools/genx_fepd_xpert.py -o data/genx/fepd_spec.hgx --gens 300
    ~/Developer/genx/run-genx-python.sh tools/genx_fepd_xpert.py --diffuse --start data/genx/fepd_spec.hgx \
        -o data/genx/fepd_diffuse.hgx --gens 150

The stack is a guess (no nominal structure was supplied), bottom-up:
substrate (MgO or Si) / FePd / iron oxide. Reasons, all from the data:
  * the specular critical edge is at 2theta ~ 0.94 deg (theta_c ~ 0.47 deg), the
    Yoneda wings of every rocking curve sit at omega ~ 0.43 deg: an Fe-Pd film
    (theta_c ~ 0.44-0.47 deg) on a lighter substrate whose own edge is hidden;
  * the true specular (specular minus the -0.1 deg offset scan) falls ~2.5
    decades faster than Fresnel by 2theta = 2.4 deg: sigma ~ 10-15 Å;
  * no clear Kiessig fringes, only a shoulder at q ~ 0.13 Å^-1; the offset scan
    has a hump at 2theta ~ 2.9 deg (q ~ 0.21) that the specular lacks, i.e.
    correlated roughness of a thin top layer: an oxide cap of a few nm.

Datasets: the true specular (2theta <= 2.4 deg, counts/s) and, with --diffuse,
the long rocking curves at 2theta = 1.75 and 2.5 deg (counts/s, x = omega)
and the -0.1 deg offset (longitudinal diffuse) scan, 2theta >= 0.3 deg (x = 2theta).
Rocking_23.csv has no sample ID and is left out until it is confirmed.
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from xray_scattering.data.xpert import read_xpert_csv, true_specular  # noqa: E402

DATA = ROOT / "data" / "experimental" / "xpert_fepd_2026-11"
SPEC_MAX_TTH = 2.4
ROCKING = [("rocking_175_long_FePd_Diffuse.csv", 1.75), ("rocking_25_long_FePd_Diffuse.csv", 2.5)]
OFFSET = "Specular_Off_Spec_7Hr_FePd_Diffuse.csv"  # longitudinal diffuse, omega = 2theta/2 + offset

# formula units per Å^3 = rho[g/cm^3] * 0.602214 / M[g/mol]
SUBSTRATES = {
    "MgO": ("fp.Mg+fp.O", 3.58 * 0.602214 / 40.304),
    "Si": ("fp.Si", 2.329 * 0.602214 / 28.0855),
}
FEPD_DENS = 10.5 * 0.602214 / (55.845 + 106.42)
FEOX_DENS = 5.24 * 0.602214 / 159.69  # Fe2O3

SCRIPT = """from numpy import *
import models.interdiff as model
from models.utils import UserVars, fp, fw, bc, bw

# BEGIN Instrument DO NOT CHANGE
from models.utils import create_fp, create_fw
inst = model.Instrument(wavelength={lam}, coords='2θ', I0=2.0e6, I0_offspec=1.0, Ibkg=0.0, restype='fast conv', res=0.01, detres=0.02, dettype='gauss', respoints=5, resintrange=2.0, footype='square beam', beamw=0.06, samplelen=10.0, taylor_n=2)
inst_fp = create_fp(inst.wavelength); inst_fw = create_fw(inst.wavelength)

fp.set_wavelength(inst.wavelength); fw.set_wavelength(inst.wavelength)
# END Instrument

# BEGIN Sample DO NOT CHANGE
Amb = model.Layer(d=0.0, dens=1.0, sigma=0.0, sigmai=0.0, f=1e-20+1e-20j)
FeOx = model.Layer(d=25.0, dens={feox}, sigma=8.0, sigmai=0.0, f=2*fp.Fe+3*fp.O)
FePd = model.Layer(d=100.0, dens={fepd}, sigma=8.0, sigmai=0.0, f=fp.Fe+fp.Pd)
Sub = model.Layer(d=0.0, dens={sub_dens}, sigma=4.0, sigmai=0.0, f={sub_f})

ML = model.Stack(Layers=[FePd, FeOx], Repetitions=1)

sample = model.Sample(Stacks=[ML], eta_z=200.0, eta_x=300.0, h=0.5, Ambient=Amb, Substrate=Sub)
# END Sample

# BEGIN Parameters DO NOT CHANGE
cp = UserVars()
cp.new_var('back', 3.0)
cp.new_var('sub_int', 0.3)
cp.new_var('fepd_int', 0.3)
cp.new_var('feox_int', 0.3)
# END Parameters

SLD = []
def Sim(data):
    I = []
    SLD[:] = []
    Sub.setSigmai(cp.getSub_int()*Sub.getSigma())
    FePd.setSigmai(cp.getFepd_int()*FePd.getSigma())
    FeOx.setSigmai(cp.getFeox_int()*FeOx.getSigma())
    # BEGIN Dataset 0 DO NOT CHANGE
    inst.setIbkg(0.0)
    d = data[0]
    I.append(sample.SimSpecular(d.x, inst))
    if _sim: SLD.append(sample.SimSLD(None, None, inst))
    # END Dataset 0
{offspec}    return I
"""

OFFSPEC = """    # BEGIN Dataset {i} DO NOT CHANGE
    inst.setIbkg(cp.getBack())
    d = data[{i}]
    I.append(sample.SimOffSpecular({tth}, {th}, inst))
    if _sim: SLD.append(sample.SimSLD(None, None, inst))
    # END Dataset {i}
"""

# name, value, fit, min, max
PARAMS_SPEC = [
    ("inst.setI0", 2.0e6, True, 5e5, 1e7),
    ("inst.setBeamw", 0.06, True, 0.02, 0.2),
    ("inst.setRes", 0.01, True, 0.003, 0.06),
    ("FeOx.setD", 25.0, True, 3.0, 100.0),
    ("FeOx.setDens", FEOX_DENS, True, 0.5 * FEOX_DENS, 1.5 * FEOX_DENS),
    ("FeOx.setSigma", 8.0, True, 1.0, 25.0),
    ("FePd.setD", 100.0, True, 20.0, 300.0),
    ("FePd.setDens", FEPD_DENS, True, 0.8 * FEPD_DENS, 1.15 * FEPD_DENS),
    ("FePd.setSigma", 8.0, True, 1.0, 25.0),
    ("Sub.setSigma", 4.0, True, 1.0, 35.0),
]
PARAMS_DIFFUSE = [
    ("inst.setI0_offspec", 1.0, True, 0.1, 10.0),
    ("inst.setDetres", 0.02, True, 0.005, 0.08),
    ("cp.setBack", 3.0, True, 0.5, 10.0),
    ("cp.setSub_int", 0.3, True, 0.0, 1.0),
    ("cp.setFepd_int", 0.3, True, 0.0, 1.0),
    ("cp.setFeox_int", 0.3, True, 0.0, 1.0),
    ("sample.setEta_x", 300.0, True, 20.0, 5000.0),
    ("sample.setEta_z", 200.0, True, 10.0, 5000.0),
    ("sample.setH", 0.5, True, 0.1, 1.0),
]


def _dataset(DataSet, name, x, y, e):
    ds = DataSet(name)
    ds.x_raw, ds.y_raw, ds.error_raw = (np.asarray(a, float) for a in (x, y, e))
    ds.x_command, ds.y_command, ds.error_command = "x", "y", "e"
    ds.use_error = True
    ds.run_command()
    return ds


def build(substrate: str, diffuse: bool, start: str | None):
    from genx import api
    from genx.data import DataSet, DataList

    old = {}
    if start:  # read first: api.load reuses one controller, so a later load would overwrite this model
        prev, _ = api.load(start, compile=False)
        old = {r[0]: r[1] for r in prev.parameters.data if r[0].strip()}

    # GenX's own example gives a model with the GUI's default settings
    base = Path(api.__file__).parent / "examples" / "X-ray_Reflectivity.hgx"
    model, opt = api.load(str(base), compile=False)

    spec = read_xpert_csv(DATA / "Specular_FePd.csv")
    off = read_xpert_csv(DATA / "Specular_Off_Spec_7Hr_FePd_Diffuse.csv")
    x, y, e = true_specular(spec, off)
    keep = (x <= SPEC_MAX_TTH) & (y > 0)
    sets = [_dataset(DataSet, "true specular", x[keep], y[keep], e[keep])]
    offspec = ""
    if diffuse:
        for i, (fname, tth) in enumerate(ROCKING, start=1):
            r = read_xpert_csv(DATA / fname)
            assert abs(r.two_theta - tth) < 1e-6
            sets.append(_dataset(DataSet, f"rocking 2θ={tth}", r.angle, r.rate, r.rate_err))
            offspec += OFFSPEC.format(i=i, tth=tth, th="d.x")
        i = len(sets)
        m = off.angle >= 0.3  # below this the scan is mostly the specular tail and footprint
        sets.append(_dataset(DataSet, f"offset {off.omega_offset:+g}", off.angle[m], off.rate[m], off.rate_err[m]))
        offspec += OFFSPEC.format(i=i, tth="d.x", th=f"d.x/2.0 + ({off.omega_offset:g})")
    model.data = DataList(sets)

    sub_f, sub_dens = SUBSTRATES[substrate]
    model.set_script(SCRIPT.format(lam=spec.wavelength, feox=FEOX_DENS, fepd=FEPD_DENS,
                                   sub_dens=sub_dens, sub_f=sub_f, offspec=offspec))
    rows = PARAMS_SPEC + (PARAMS_DIFFUSE if diffuse else [])
    rows = [(n, old.get(n, v), f, lo, hi) for (n, v, f, lo, hi) in rows]  # earlier fit's values
    model.parameters.data = [[n, float(v), bool(f), float(lo), float(hi), "-"] for n, v, f, lo, hi in rows]
    model.set_fom_func(__import__("genx.fom_funcs", fromlist=["log"]).log)
    model.compile_script()
    return api, model, opt


def fit(api, model, opt, gens: int, pop: int):
    opt.set_max_generations(gens)
    opt.set_use_max_generations(True)
    opt.set_pop_size(pop)
    opt.set_use_pop_mult(False)
    opt.set_use_start_guess(True)
    opt.set_use_parallel_processing(False)  # GenX workers fail silently here (no fit, instant return)
    model.simulate()
    t0 = time.time()
    opt.start_fit(model)
    while opt.is_running():
        time.sleep(0.5)
    model.parameters.set_value_pars(opt.best_vec)
    model.simulate()
    print(f"fit: {gens} generations in {(time.time() - t0) / 60:.1f} min, FOM {model.fom:.5g}")


def main():
    sys.path.insert(0, str(Path(__import__("genx").__path__[0])))  # model scripts import "models.*"
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--substrate", choices=sorted(SUBSTRATES), default="MgO")
    ap.add_argument("--diffuse", action="store_true", help="add the rocking curves and lateral parameters")
    ap.add_argument("--start", help="take starting values from this .hgx")
    ap.add_argument("--gens", type=int, default=0, help="DiffEv generations (0 = build only)")
    ap.add_argument("--pop", type=int, default=40)
    a = ap.parse_args()

    api, model, opt = build(a.substrate, a.diffuse, a.start)
    if a.gens:
        fit(api, model, opt, a.gens, a.pop)
    else:
        model.simulate()
        print(f"built, FOM {model.fom:.5g}")
    for r in model.parameters.data:
        if r[0].strip():
            print(f"  {r[0]:<22} {r[1]:12.5g}  [{r[3]:.4g}, {r[4]:.4g}]{'  fit' if r[2] else ''}")
    os.makedirs(Path(a.out).parent, exist_ok=True)
    api.save(a.out, model, opt)
    print("saved", a.out)


if __name__ == "__main__":
    main()
