"""Sputtered W/Si multilayers of Salditt et al., Phys. Rev. B 54, 5860 (1996).

"Interfacial roughness and related growth mechanisms in sputtered W/Si
multilayers", T. Salditt, D. Lott, T. H. Metzger, J. Peisl, G. Vignaud,
P. Hoghoj, O. Scharpf, P. Hinze, R. Lauer. doi:10.1103/PhysRevB.54.5860.

Amorphous W/Si, 60 bilayers, rf-sputtered on Si(110) wafers with native oxide,
top layer always Si. Samples differ in Ar pressure and substrate bias
(Table I): A 3.3e-3 mbar, B 5.3e-3, C 20e-3 (above the thermalization
threshold), D 5.1e-3, E 5.1e-3 with 130 V bias. F (230 V bias) had no
well-defined period and was not analysed in the paper, so it is left out.

Specular (Table II and Sec. II, Cu K-alpha1, Parratt + Nevot-Croce, densities
rho_Si = 2.0 and rho_W = 16 g/cm^3, one sigma per material through the stack):
  A [Si 68.5 / W 28.5] x 60, sigma_Si 2.5, sigma_W 5
  B 4 stacks x 15 bilayers, d = 114, 113, 106, 102.5 Å bottom to top
    (Si fraction 78.5/108.5), sigma 3, SiO2 cap 15 Å at 2.65 g/cm^3
  C [Si 43 / W 37] x 60, sigma_Si 13, sigma_W 16, SiO2 cap 40 Å at 2.5 g/cm^3,
    sigma 13 (the paper calls this fit unsatisfactory)
  D [Si 37 / W 51] x 60, sigma_Si 3, sigma_W 6
  E 4 stacks x 15, d = 77.5, 79, 80.2, 83.2 Å (order not reliable),
    d_Si = 0.74 d, sigma_Si 3, sigma_W 4.5, SiO2 cap 25 Å at 2.2 g/cm^3, sigma 3
Table II lists B's bilayer as 118.5 Å, but its own sublayers (78.5 + 30) and
the four stack periods average ~109 Å, so the stacks are used.

Diffuse (Secs. IV-V):
  Self-correlation: A, B, D, E are logarithmic (Hurst h -> 0; the paper rules
    out h > 0.1); lateral xi ~ 1500 (A), 900 (B), 1600 (D, E) Å. BornAgain's
    self-affine spectrum vanishes at h = 0, so h = 0.1 is used. C is
    self-affine with h = 0.7 and xi ~ 150 Å.
  Cross-correlation: Edwards-Wilkinson, sigma_ij ~ exp(-nu q^2 |z_i - z_j|),
    i.e. vertical correlation length xi_perp = 1 / (nu q^2). Bilayer-average
    nu = (d_Si nu_Si + d_W nu_W) / d with A: nu_Si 8.4, nu_W 0; D, E: nu_Si 4,
    nu_W 3 (Å). B was not evaluated; it uses the A/D/E mean. C does not follow
    EW: xi_perp ~ q^-1.37, about 235 Å at q = 0.1 Å^-1 (read from Fig. 6(b),
    FWHM = 2 / xi_perp).
  BornAgain: SpatialFrequencyCrosscorrelation(d0, f0, power) gives depth
    d0 (f0/f)^power with f = q / 2 pi in cycles/nm (checked numerically).

Optical constants: Cu K-alpha at the paper's densities (W f' -5.0, mu/rho 172;
Si f' 0.25, mu/rho 63.7). Native oxide on the substrate is not modelled.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

PAPER = "Salditt et al., Phys. Rev. B 54, 5860 (1996)"
SAMPLES = ("A", "B", "C", "D", "E")

OPTICS = {  # Cu K-alpha delta, beta at the paper's densities
    "W": dict(delta=3.85e-5, beta=3.37e-6, color=(0.35, 0.35, 0.40)),  # 16 g/cm3
    "Si": dict(delta=6.50e-6, beta=1.56e-7, color=(0.05, 0.30, 0.95)),  # 2.0 g/cm3
    "Si substrate": dict(delta=7.58e-6, beta=1.81e-7, color=(0.10, 0.35, 0.85)),  # bulk 2.33
}
SIO2 = {2.65: (8.58e-6, 1.17e-7), 2.5: (8.09e-6, 1.10e-7), 2.2: (7.12e-6, 9.68e-8)}
SIO2_COLOR = (0.55, 0.45, 0.35)

# periods bottom-up as (n_bilayers, d_Si, d_W)
_STACKS = {
    "A": [(60, 68.5, 28.5)],
    "B": [(15, round(d * 78.5 / 108.5, 2), round(d * 30 / 108.5, 2)) for d in (114, 113, 106, 102.5)],
    "C": [(60, 43.0, 37.0)],
    "D": [(60, 37.0, 51.0)],
    "E": [(15, round(0.74 * d, 2), round(0.26 * d, 2)) for d in (77.5, 79, 80.2, 83.2)],
}

_nu_A = 68.5 * 8.4 / 97.0
_nu_D = (37 * 4 + 51 * 3) / 88.0
_nu_E = (59 * 4 + 21 * 3) / 80.0

PAPER_VALUES = {
    # sigma_Si, sigma_W, cap (d, rho, sigma) or None, hurst, xi (Å), cross-correlation
    "A": dict(sig_si=2.5, sig_w=5.0, cap=None, hurst=0.1, xi=1500, nu=_nu_A),
    "B": dict(sig_si=3.0, sig_w=3.0, cap=(15.0, 2.65, 3.0), hurst=0.1, xi=900,
              nu=(_nu_A + _nu_D + _nu_E) / 3),
    "C": dict(sig_si=13.0, sig_w=16.0, cap=(40.0, 2.5, 13.0), hurst=0.7, xi=150,
              xi_perp_at=(0.1, 235.0), power=1.37),
    "D": dict(sig_si=3.0, sig_w=6.0, cap=None, hurst=0.1, xi=1600, nu=_nu_D),
    "E": dict(sig_si=3.0, sig_w=4.5, cap=(25.0, 2.2, 3.0), hurst=0.1, xi=1600, nu=_nu_E),
}
DEPOSITION = {
    "A": "Ar 3.3e-3 mbar, no bias", "B": "Ar 5.3e-3 mbar, no bias",
    "C": "Ar 20e-3 mbar (thermalized), no bias", "D": "Ar 5.1e-3 mbar, no bias",
    "E": "Ar 5.1e-3 mbar, 130 V bias",
}
F0 = 0.01  # nm^-1, reference spatial frequency handed to BornAgain


@dataclass(frozen=True)
class WSiParams:
    sample: str = "A"
    sigma_scale: float = 1.0
    hurst: float = 0.1
    eta_x: float = 1500.0  # Å
    eta_z: float = 1e5  # Å, used only when paper_crosscorr is False
    paper_crosscorr: bool = True

    @property
    def period(self) -> float:
        n_tot = sum(n for n, _, _ in _STACKS[self.sample])
        return sum(n * (a + b) for n, a, b in _STACKS[self.sample]) / n_tot

    def layers(self) -> list[dict]:
        """Finite layers from the surface down, each with its top-interface sigma."""
        v = PAPER_VALUES[self.sample]
        out = []
        for n, d_si, d_w in _STACKS[self.sample]:  # bottom-up; each period is W then Si
            for _ in range(n):
                out.append(self._layer("W", d_w, v["sig_w"]))
                out.append(self._layer("Si", d_si, v["sig_si"]))
        if v["cap"]:
            d, rho, sig = v["cap"]
            delta, beta = SIO2[rho]
            out.append(dict(name="SiO2 cap", d=d, delta=delta, beta=beta,
                            sigma=sig * self.sigma_scale, color=SIO2_COLOR))
        return out[::-1]

    def _layer(self, mat, d, sigma):
        o = OPTICS[mat]
        return dict(name=mat, d=d, delta=o["delta"], beta=o["beta"],
                    sigma=sigma * self.sigma_scale, color=o["color"])

    def substrate_layer(self) -> dict:
        o = OPTICS["Si substrate"]
        sig = PAPER_VALUES[self.sample]["sig_si"] * self.sigma_scale
        return dict(name="Si substrate", delta=o["delta"], beta=o["beta"], sigma=sig, color=o["color"])

    def crosscorr_nm(self) -> tuple[float, float, float] | None:
        """(depth at F0 in nm, F0 in 1/nm, power) for SpatialFrequencyCrosscorrelation."""
        if not self.paper_crosscorr:
            return None
        v = PAPER_VALUES[self.sample]
        q0 = 2 * math.pi * F0 / 10.0  # Å^-1
        if "nu" in v:
            depth = 1.0 / (v["nu"] * q0**2)  # Å, Edwards-Wilkinson
            power = 2.0
        else:
            q1, xi1 = v["xi_perp_at"]
            power = v["power"]
            depth = xi1 * (q1 / q0) ** power
        return depth / 10.0, F0, power


def xi_perp(p: WSiParams, q: float) -> float:
    """Vertical correlation length (Å) at lateral q (Å^-1) used for this sample."""
    d0, f0, power = p.crosscorr_nm()
    return 10.0 * d0 * (2 * math.pi * f0 / 10.0 / q) ** power


def stack_label(p: WSiParams) -> str:
    st = _STACKS[p.sample]
    if len(st) == 1:
        n, a, b = st[0]
        s = f"[W {b:g} / Si {a:g} Å] x {n}"
    else:
        s = "4 x 15 bilayers, d = " + ", ".join(f"{a + b:.1f}" for _, a, b in st) + " Å"
    cap = PAPER_VALUES[p.sample]["cap"]
    return s + (f" + SiO2 {cap[0]:g} Å" if cap else "")
