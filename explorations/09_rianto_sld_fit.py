"""Re-derive the CoFe/Pt/CoFe/Al layer table in xray_scattering.sim.cofe_pt.

Fits an erf-step slab model to the structural SLD profiles published with
Rianto et al., Commun. Phys. 9, 330 (2026). Download the authors' archive
("Data for Manuscript.zip", doi:10.15128/r2zs25x8540, md5
0f35813da92ff2eb86f48c67168e2d27), unzip it, then run from the repo root:

    .venv/bin/python explorations/09_rianto_sld_fit.py /path/to/unzipped/DOI

The files "Figure 1/S SLD Pt *.txt" hold depth (in Å from the substrate,
despite the 'nm' header), SLD (≈ e/Å^3 at the Pt L3 edge) and error. The
11 nm export has a non-physical negative tail above ~370 Å, so z >= 360 Å
is dropped. Prints one JSON block of thicknesses, densities and widths.
"""

from __future__ import annotations

import glob
import json
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf

NAMES = ["CoFe_bot", "Pt", "CoFe_top", "Al", "AlOx1", "AlOx2"]  # then vacuum
IFACES = ["sub/CoFe", "CoFe/Pt", "Pt/CoFe", "CoFe/Al", "Al/AlOx1", "AlOx1/AlOx2", "AlOx2/vac"]


def model(p, z, rho_sub):
    n = len(NAMES)
    zs = np.cumsum(p[: n + 1])  # interface heights; first is the substrate top
    sig = p[n + 1 : 2 * n + 2]
    rho = np.r_[rho_sub, p[2 * n + 2 :], 0.0]
    out = np.full_like(z, rho_sub)
    for i in range(n + 1):
        out += (rho[i + 1] - rho[i]) * 0.5 * (1 + erf((z - zs[i]) / (np.sqrt(2) * sig[i])))
    return out


def fit(path: str, pt_nm: float) -> dict:
    z, s, _ = np.loadtxt(path, unpack=True)
    keep = z < 360
    z, s = z[keep], s[keep]
    rho_sub = s[0]
    p0 = np.r_[0, 75, 10 * pt_nm, 35, 50, 30, 60, [4, 7, 4, 4, 5, 10, 30], 2.2, 4.1, 2.2, 0.8, 1.1, 0.5]
    lo = np.r_[-20, 10, 5, 5, 5, 1, 1, [0.5] * 7, 1, 1, 1, 0.3, 0.3, 0.0]
    hi = np.r_[20, 150, 160, 80, 120, 150, 200, [40] * 7, 4, 6, 4, 2, 2, 2]
    r = least_squares(lambda p: model(p, z, rho_sub) - s, p0, bounds=(lo, hi))
    p, n = r.x, len(NAMES)
    return dict(
        substrate_rho=round(float(rho_sub), 3),
        rms_resid=round(float(np.sqrt(np.mean(r.fun**2))), 4),
        layers={nm: dict(d=round(p[1 + i], 1), rho=round(p[2 * n + 2 + i], 3)) for i, nm in enumerate(NAMES)},
        sigma={k: round(p[n + 1 + i], 1) for i, k in enumerate(IFACES)},
    )


if __name__ == "__main__":
    root = sys.argv[1]
    out = {}
    for f in sorted(glob.glob(root + "/Figure 1/S SLD*.txt")):
        lab = f.split("Pt ")[1].replace(" nm.txt", "")
        out[lab] = fit(f, float(lab))
    print(json.dumps(out, indent=1))
