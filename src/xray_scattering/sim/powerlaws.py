"""Power laws on log-log plots: fitting, analytic exponents, and Salditt's values.

Salditt et al., Phys. Rev. B 54, 5860 (1996), reports these exponents:
  Sec. II / Fig. 2  longitudinal diffuse ~ q_z^-2.5..-3 (A, B, D, E), q_z^-4..-4.5 (C)
  Sec. IV / Fig. 6  Bragg-sheet FWHM ~ q^z, z = 2 +- 0.2 (A, D, E), 1.37 (C)
  Sec. V / Figs. 8-9  diffuse S(q_par) ~ q^-gamma: A 1.59 (1.56 +- 0.05), B 1.8 +- 0.1,
                      D ~1, E 2.1 +- 0.1; C self-affine with H = 0.7
"""

from __future__ import annotations

import numpy as np


def fit_slope(x, y, xmin: float | None = None, xmax: float | None = None):
    """Least-squares slope of log y vs log x over [xmin, xmax]. Returns (slope, prefactor)
    or (nan, nan) if fewer than 3 usable points."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if xmin is not None:
        m &= x >= xmin
    if xmax is not None:
        m &= x <= xmax
    if m.sum() < 3:
        return float("nan"), float("nan")
    s, b = np.polyfit(np.log(x[m]), np.log(y[m]), 1)
    return float(s), float(np.exp(b))


# Growth (1+1D unless noted), Barabasi & Stanley (1995)
BETA = {"random deposition": 0.5, "Edwards-Wilkinson": 0.25, "Mullins": 0.375, "KPZ": 1 / 3}
Z_DYN = {"random deposition": float("nan"), "Edwards-Wilkinson": 2.0, "Mullins": 4.0, "KPZ": 1.5}
HURST_1D = {"random deposition": float("nan"), "Edwards-Wilkinson": 0.5, "Mullins": 1.5, "KPZ": 0.5}


def psd_slope(model: str) -> float:
    """Stationary P(q) ~ q^-slope for the linear models (any dimension)."""
    return {"Edwards-Wilkinson": 2.0, "Mullins": 4.0, "random deposition": 0.0, "KPZ": 2.0}[model]


def gamma_self_affine(H: float) -> float:
    """2D surface, small q_z sigma: S(q_par) ~ q^-(2 + 2H)."""
    return 2.0 + 2.0 * H


def gamma_log_B(qz: float, B: float) -> float:
    """Logarithmic C(r) = A - B ln r: e^{q_z^2 C} ~ r^{-q_z^2 B}, so S ~ q^-(2 - q_z^2 B)."""
    return 2.0 - qz**2 * B


def gamma_log(qz_sigma: float) -> float:
    """Logarithmic C(r) = A - B ln r with B = sigma^2/2: S ~ q^-(2 - (q_z sigma)^2 / 2).

    Paper Sec. V; valid for (q_z sigma)^2 < 4.
    """
    return 2.0 - 0.5 * qz_sigma**2


def fresnel_tail() -> float:
    return 4.0


# Second Bragg sheet q_z = 2 (2 pi / d) and the sigma Salditt uses with B = sigma^2 / 2 (Sec. V)
PAPER_GAMMA_POINTS = {
    "A": dict(qz=4 * 3.14159265 / 97.0, sigma=7.0, gamma=1.59),
    "B": dict(qz=4 * 3.14159265 / 109.0, sigma=5.5, gamma=1.8),
    "D": dict(qz=4 * 3.14159265 / 88.0, sigma=7.0, gamma=1.0),
    "E": dict(qz=4 * 3.14159265 / 80.0, sigma=3.0, gamma=2.1),
}

PAPER_EXPONENTS = {
    "gamma": {"A": 1.59, "B": 1.8, "D": 1.0, "E": 2.1},
    "gamma_C_H": 0.7,
    "z": {"A": 2.0, "C": 1.37, "D": 2.0, "E": 2.0},
    "long_diffuse": {"A": (2.5, 3.0), "C": (4.0, 4.5)},
    "xi_par": {"A": 1500.0, "B": 900.0, "C": 150.0, "D": 1600.0, "E": 1600.0},
}
