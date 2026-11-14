"""BornAgain 25 off-specular toy: Fe/Si multilayer with rough interfaces.

Run with the BornAgain venv (not the main .venv), from the repo root:

    .venv-ba/bin/python explorations/07_bornagain_fesi.py

Physics lives in xray_scattering.sim.bornagain_fesi (also used by the app's
BornAgain tab). Standalone version of the model in interdiff_ba.py (no GenX).
Per interface: ErfTransient profile + SelfAffineFractalModel(sigma, h, eta_x),
interfaces tied by CommonDepthCrosscorrelation(eta_z).

ILLUSTRATIVE numbers, not Artur's sample; see the module for the layer values.
"""

from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from xray_scattering.sim.bornagain_fesi import FeSiParams, bragg_alpha, offspec, specular

PLOTS = Path(__file__).resolve().parent / "plots"
BASE = FeSiParams()


def offspec_panel(ax, p: FeSiParams, title: str):
    ai, af, I = offspec(p)
    im = ax.pcolormesh(ai, af, np.log10(np.maximum(I, 1e-14)), shading="auto", vmin=-10, vmax=-1)
    ax.plot([ai[0], ai[-1]], [ai[0], ai[-1]], "w--", lw=0.6)  # specular ridge
    ax.axhline(bragg_alpha(p), color="w", lw=0.5, ls=":")
    ax.axvline(bragg_alpha(p), color="w", lw=0.5, ls=":")
    ax.set_title(title)
    ax.set_xlabel(r"$\alpha_i$ (deg)")
    ax.grid(False)
    return im


def main() -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(6, 4))
    for sig in (2.0, 5.0, 8.0):
        q, R = specular(replace(BASE, sigma=sig))
        ax.semilogy(q, R, label=rf"$\sigma$={sig:g} Å")
    ax.set(xlabel=r"$q_z$ (Å$^{-1}$)", ylabel="R", title="Specular: Fe/Si x10, roughness sweep")
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS / "07a_specular_sigma.png", dpi=150)
    plt.close(fig)

    cases = [(1e5, "conformal ($\\eta_z$=1e5 Å)"), (300.0, "partial ($\\eta_z$=300 Å)"), (10.0, "uncorrelated ($\\eta_z$=10 Å)")]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, (ez, lab) in zip(axs, cases):
        im = offspec_panel(ax, replace(BASE, eta_z=ez), lab)
    axs[0].set_ylabel(r"$\alpha_f$ (deg)")
    fig.colorbar(im, ax=axs, label=r"log$_{10}$ I")
    fig.savefig(PLOTS / "07b_offspec_eta_z.png", dpi=150)
    plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, ex in zip(axs, (300.0, 1000.0, 3000.0)):
        im = offspec_panel(ax, replace(BASE, eta_x=ex), rf"$\eta_x$={ex:g} Å")
    axs[0].set_ylabel(r"$\alpha_f$ (deg)")
    fig.colorbar(im, ax=axs, label=r"log$_{10}$ I")
    fig.savefig(PLOTS / "07c_offspec_eta_x.png", dpi=150)
    plt.close(fig)
    print("wrote", sorted(p.name for p in PLOTS.glob("07*.png")))


if __name__ == "__main__":
    main()
