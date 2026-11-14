"""Real-space view of the Fe/Si roughness model (BornAgain 3D viewer).

Run with the BornAgain venv, from the repo root:

    .venv-ba/bin/python explorations/08_bornagain_3d.py            # PNG figures
    .venv-ba/bin/python explorations/08_bornagain_3d.py --show --eta-z 10

--show opens BornAgain's interactive VTK window (separate process; rotate and
zoom with the mouse) for one parameter set. Without it, three montage figures
plus a real-space vs off-specular comparison are written to plots/.

Renders are one seeded random realisation, so only the parameter you change
differs between panels. sigma is EXAGGERATED (15 Å, vs 5 Å in 07) and the stack
is 3 bilayers, otherwise the relief is invisible next to a 100 nm patch.
Red = Fe, blue = Si, vacuum on top, Si substrate below.
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from xray_scattering.sim.bornagain_fesi import FeSiParams, bragg_alpha, offspec, sample_3d

PLOTS = Path(__file__).resolve().parent / "plots"
BASE = FeSiParams(sigma=15.0, eta_x=300.0, n_bilayers=3)
VIEW = dict(window_size=(900, 600), elevation=12, azimuth=30, beams=False, zoom=1.6)
SIZE_NM = 100.0


def render(p: FeSiParams, tmp: Path, name: str) -> np.ndarray:
    path = tmp / f"{name}.png"
    sample_3d(p, SIZE_NM, seed=0, filename=str(path), **VIEW)
    img = plt.imread(path)
    return img[40:, 20:-60]  # trim the white margin a little


def montage(cases, title, fname, tmp):
    fig, axs = plt.subplots(1, len(cases), figsize=(5 * len(cases), 4))
    for ax, (p, label) in zip(np.atleast_1d(axs), cases):
        ax.imshow(render(p, tmp, label[:6].replace(" ", "_") + str(abs(hash(label)))))
        ax.set_title(label, fontsize=10)
        ax.axis("off")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS / fname, dpi=130)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--show", action="store_true", help="open the interactive 3D window")
    ap.add_argument("--sigma", type=float, default=BASE.sigma)
    ap.add_argument("--hurst", type=float, default=BASE.hurst)
    ap.add_argument("--eta-x", type=float, default=BASE.eta_x)
    ap.add_argument("--eta-z", type=float, default=BASE.eta_z)
    ap.add_argument("--bilayers", type=int, default=BASE.n_bilayers)
    ap.add_argument("--size-nm", type=float, default=SIZE_NM)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    if a.show:
        p = FeSiParams(sigma=a.sigma, hurst=a.hurst, eta_x=a.eta_x, eta_z=a.eta_z, n_bilayers=a.bilayers)
        proc = sample_3d(p, a.size_nm, seed=a.seed, window_size=(1100, 800), elevation=15, azimuth=30)
        print("viewer opened; close the window to exit")
        if proc is not None and hasattr(proc, "wait"):
            proc.wait()
        return

    PLOTS.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix="ba3d_"))
    ez = [(replace(BASE, eta_z=v), lab) for v, lab in
          ((1e5, "conformal (η_z=1e5 Å)"), (100.0, "partial (η_z=100 Å)"), (10.0, "uncorrelated (η_z=10 Å)"))]
    montage(ez, "Out-of-plane correlation η_z (σ=15 Å, η_x=300 Å)", "08a_3d_eta_z.png", tmp)
    ex = [(replace(BASE, eta_x=v), f"η_x={v:g} Å") for v in (100.0, 300.0, 900.0)]
    montage(ex, "In-plane correlation η_x (σ=15 Å, conformal)", "08b_3d_eta_x.png", tmp)
    sg = [(replace(BASE, sigma=v), f"σ={v:g} Å") for v in (5.0, 15.0, 30.0)]
    montage(sg, "rms roughness σ (η_x=300 Å, conformal)", "08c_3d_sigma.png", tmp)

    # real space (top) vs the off-specular map it produces (bottom)
    fig, axs = plt.subplots(2, 3, figsize=(15, 8))
    for col, (p, lab) in enumerate(ez):
        axs[0, col].imshow(render(p, tmp, f"cmp{col}"))
        axs[0, col].set_title(lab, fontsize=10)
        axs[0, col].axis("off")
        ai, af, I = offspec(p, n=50)
        im = axs[1, col].pcolormesh(ai, af, np.log10(np.maximum(I, 1e-14)), shading="auto", vmin=-10, vmax=-1)
        axs[1, col].plot([ai[0], ai[-1]], [ai[0], ai[-1]], "w--", lw=0.6)
        axs[1, col].axhline(bragg_alpha(p), color="w", lw=0.5, ls=":")
        axs[1, col].axvline(bragg_alpha(p), color="w", lw=0.5, ls=":")
        axs[1, col].set(xlabel=r"$\alpha_i$ (deg)", ylabel=r"$\alpha_f$ (deg)")
        axs[1, col].grid(False)
    fig.suptitle("Real space (top) and its off-specular map (bottom), 3 bilayers, σ=15 Å", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOTS / "08d_realspace_vs_offspec.png", dpi=130)
    print("wrote", sorted(p.name for p in PLOTS.glob("08*.png")))


if __name__ == "__main__":
    main()
