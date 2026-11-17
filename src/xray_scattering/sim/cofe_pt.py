"""CoFe/Pt/CoFe/Al trilayers of Rianto et al., Commun. Phys. 9, 330 (2026).

"The role of proximity induced magnetization in interlayer coupling in
ferromagnetic/heavy metal/ferromagnetic multilayers", doi:10.1038/s42005-026-02761-x.
Magnetron-sputtered at room temperature on thermally oxidised Si:
  substrate / Co10Fe90 7.5 nm / Pt d / Co10Fe90 3.5 nm / Al 7 nm (surface oxidised),
with d = 2.1, 4.2, 6.4, 8.3, 11.0 nm.

Layer values below come from erf-step slab fits to the authors' published
structural SLD profiles (Durham data archive, doi:10.15128/r2zs25x8540,
"Figure 1/S SLD Pt *.txt"; GenX fits of Pt L3-edge specular data). The depth
column in those files is in Å from the substrate surface, although its header
says nm. The fits reproduce the profiles to <= 0.005 e/Å^3 rms and give
CoFe/Pt ~ 7 Å and Pt/CoFe ~ 4 Å widths, matching the paper's ~0.7 and ~0.4 nm.
The 8.3 nm sample had no reflectivity measured; its values are the mean of
the other four with Pt set to the nominal 83 Å.

Interface widths are used as BornAgain roughness sigma (the paper's diffuse
scans found intermixing "extremely small"). Lateral correlation length, Hurst
exponent and vertical correlation are in the paper's Supplementary Table I,
which is not in the published data, so they are free sliders here.

Optical constants: Cu K-alpha. delta and beta are bulk values (f1 = Z + f',
International Tables mu/rho) scaled by fitted / bulk electron density. Pt is
kept at bulk density: its fitted density is ~18% low only because the data
were taken at the Pt L3 edge (f' ~ -14 there). The substrate's fitted
density (0.80 e/Å^3) is above bulk SiO2 (0.66) and is used as fitted.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

PAPER = "Rianto et al., Commun. Phys. 9, 330 (2026)"
PT_THICKNESSES = ("2.1", "4.2", "6.4", "8.3", "11.0")

# composition: bulk Cu K-alpha delta, beta, Z-based electron density (e/Å^3), colour
BULK = {
    "CoFe": dict(delta=2.25e-5, beta=3.01e-6, rho_e=2.225, color=(0.20, 0.55, 0.95)),
    "Pt": dict(delta=5.17e-5, beta=4.94e-6, rho_e=5.165, color=(0.70, 0.70, 0.72)),
    "Al": dict(delta=8.47e-6, beta=1.66e-7, rho_e=0.783, color=(0.25, 0.55, 0.30)),
    "AlOx": dict(delta=1.26e-5, beta=1.55e-7, rho_e=1.166, color=(0.45, 0.70, 0.45)),  # Al2O3 3.95 g/cm3
    "SiO2": dict(delta=7.12e-6, beta=9.68e-8, rho_e=0.662, color=(0.55, 0.45, 0.35)),
}

# Slab fits to the published SLD profiles: (name, composition, thickness Å, fitted e/Å^3),
# bottom-up, and the width (Å) of each interface from substrate/CoFe up to the surface.
_FITS = {
    "2.1": dict(
        layers=[("CoFe 7.5 nm", "CoFe", 73.9, 2.236), ("Pt", "Pt", 21.3, 4.242),
                ("CoFe 3.5 nm", "CoFe", 34.3, 2.236), ("Al", "Al", 50.2, 0.801),
                ("Al oxide", "AlOx", 53.1, 1.136), ("Al oxide (surface)", "AlOx", 49.3, 0.668)],
        sigma=[3.2, 6.8, 4.8, 4.4, 7.0, 13.4, 18.6],
    ),
    "4.2": dict(
        layers=[("CoFe 7.5 nm", "CoFe", 75.7, 2.236), ("Pt", "Pt", 42.1, 4.238),
                ("CoFe 3.5 nm", "CoFe", 35.1, 2.236), ("Al", "Al", 56.0, 0.799),
                ("Al oxide", "AlOx", 46.4, 1.073), ("Al oxide (surface)", "AlOx", 41.1, 0.326)],
        sigma=[3.0, 7.2, 4.0, 3.9, 9.6, 20.2, 14.9],
    ),
    "6.4": dict(
        layers=[("CoFe 7.5 nm", "CoFe", 75.0, 2.236), ("Pt", "Pt", 63.9, 4.238),
                ("CoFe 3.5 nm", "CoFe", 34.6, 2.236), ("Al", "Al", 75.5, 0.809),
                ("Al oxide", "AlOx", 5.2, 1.669), ("Al oxide (surface)", "AlOx", 26.8, 1.328)],
        sigma=[3.1, 7.5, 3.8, 3.7, 16.6, 6.8, 18.8],
    ),
    "11.0": dict(
        layers=[("CoFe 7.5 nm", "CoFe", 75.6, 2.236), ("Pt", "Pt", 109.6, 4.238),
                ("CoFe 3.5 nm", "CoFe", 36.0, 2.238), ("Al", "Al", 22.7, 0.806),
                ("Al oxide", "AlOx", 56.3, 1.359), ("Al oxide (surface)", "AlOx", 1.0, 0.863)],
        sigma=[2.7, 7.3, 3.9, 3.9, 10.1, 10.1, 40.0],
    ),
}
SUBSTRATE_RHO_E = 0.802


def _mean_fit(pt_angstrom: float) -> dict:
    fits = list(_FITS.values())
    layers = []
    for i, (name, comp, _, _) in enumerate(fits[0]["layers"]):
        d = float(np.mean([f["layers"][i][2] for f in fits]))
        rho = float(np.mean([f["layers"][i][3] for f in fits]))
        layers.append((name, comp, pt_angstrom if comp == "Pt" else round(d, 1), round(rho, 3)))
    sigma = [round(float(np.mean([f["sigma"][j] for f in fits])), 1) for j in range(7)]
    return dict(layers=layers, sigma=sigma)


FITS = {**_FITS, "8.3": _mean_fit(83.0)}


@dataclass(frozen=True)
class CoFePtParams:
    pt: str = "2.1"  # nominal Pt spacer thickness, nm (one of PT_THICKNESSES)
    sigma_scale: float = 1.0  # multiplies every fitted interface width
    hurst: float = 0.5  # not in the published data
    eta_x: float = 300.0  # Å, not in the published data
    eta_z: float = 1e5  # Å, not in the published data

    @property
    def measured(self) -> bool:
        return self.pt in _FITS

    def layers(self) -> list[dict]:
        return layers_top_down(self)

    def substrate_layer(self) -> dict:
        return substrate(self)

    def crosscorr_nm(self):
        return None  # frequency-independent: CommonDepthCrosscorrelation(eta_z)


def optical(comp: str, rho_e_fit: float) -> tuple[float, float]:
    """Cu K-alpha (delta, beta) for a layer: bulk values scaled by density."""
    b = BULK[comp]
    s = 1.0 if comp == "Pt" else rho_e_fit / b["rho_e"]
    return b["delta"] * s, b["beta"] * s


def layers_top_down(p: CoFePtParams) -> list[dict]:
    """Finite layers from the surface down, each with its top-interface sigma."""
    fit = FITS[p.pt]
    out = []
    for (name, comp, d, rho), sig in zip(fit["layers"], fit["sigma"][1:]):
        delta, beta = optical(comp, rho)
        out.append(dict(name=name, comp=comp, d=d, delta=delta, beta=beta,
                        sigma=sig * p.sigma_scale, color=BULK[comp]["color"]))
    return out[::-1]


def substrate(p: CoFePtParams) -> dict:
    delta, beta = optical("SiO2", SUBSTRATE_RHO_E)
    return dict(name="SiO2/Si substrate", comp="SiO2", delta=delta, beta=beta,
                sigma=FITS[p.pt]["sigma"][0] * p.sigma_scale, color=BULK["SiO2"]["color"])


def stack_label(p: CoFePtParams) -> str:
    return " / ".join(f"{l['comp']} {l['d']:g}" for l in layers_top_down(p)[::-1]) + " Å"
