"""Precompute BornAgain specular and off-specular results for Salditt's W/Si samples.

The Explore tab's last stage shows these beside its numpy model. BornAgain
does not run in the Pyodide build, so the results ship as a small app asset.

    python tools/precompute_wsi_bornagain.py            # all samples, ~7 min
    python tools/precompute_wsi_bornagain.py --n 60     # quicker, coarser maps

Writes app/data/wsi_bornagain.npz with, per sample X in A-E:
    X_qz, X_R                 specular (Cu K-alpha, Parratt + Nevot-Croce in BornAgain)
    X_ai, X_af, X_I           off-specular map, I[af, ai], angles in degrees
Paper parameters come from xray_scattering.sim.wsi_salditt (Table II, Secs. IV-V).
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from xray_scattering.sim import bornagain_fesi as ba  # noqa: E402
from xray_scattering.sim import wsi_salditt as ws  # noqa: E402

OUT = ROOT / "app" / "data" / "wsi_bornagain.npz"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=100, help="off-specular map size (n x n)")
    ap.add_argument("--samples", default="".join(ws.SAMPLES))
    args = ap.parse_args()
    if not ba.available():
        print("BornAgain is not installed", file=sys.stderr)
        return 1
    out: dict[str, np.ndarray] = {}
    if OUT.exists():
        out.update(np.load(OUT))
    for s in args.samples:
        p = ws.WSiParams(sample=s)
        t0 = time.perf_counter()
        qz, R = ba.specular(p, a_min=0.05, a_max=6.0, npts=900)
        ai, af, I = ba.offspec(p, n=args.n, a_max=3.0)
        out.update({f"{s}_qz": qz.astype(np.float32), f"{s}_R": R.astype(np.float32),
                    f"{s}_ai": ai.astype(np.float32), f"{s}_af": af.astype(np.float32),
                    f"{s}_I": I.astype(np.float32)})
        OUT.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(OUT, **out)
        print(f"sample {s}: {time.perf_counter() - t0:.0f} s", flush=True)
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
