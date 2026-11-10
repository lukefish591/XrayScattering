from __future__ import annotations

import numpy as np

from xray_scattering.sim.hankel import cosine_taper
from xray_scattering.sim.params import SurfaceParams1D
from xray_scattering.sim.surface1d import C_of_x


def xmax_for(p: SurfaceParams1D) -> float:
    """Real-space cutoff for the cosine transform. Capped at L/2 so the box stays periodic-safe."""
    return min(max(6.0 * p.xi, 0.4 * p.L), 0.5 * p.L)


def sdiff_1d(qx, qz: float, C_of_x_fn, Xmax: float, nx: int = 800):
    """Born diffuse kernel along q_x at fixed q_z (constants dropped).

    S(q_x) ∝ e^{-q_z² σ²}/q_z² · ∫_{-X}^{X} cos(q_x x) (e^{q_z² C(x)} - 1) dx
    C is even, so the full-line integral is 2 ∫_0^X.
    """
    qx = np.atleast_1d(np.asarray(qx, dtype=float))
    x = np.linspace(0.0, Xmax, nx)
    C = np.asarray(C_of_x_fn(x), dtype=float) * cosine_taper(x, Xmax)
    sigma2 = float(np.asarray(C_of_x_fn(np.array([0.0]))).reshape(-1)[0])
    kernel = np.exp(qz**2 * C) - 1.0
    integrand = kernel[None, :] * np.cos(qx[:, None] * x[None, :])
    half = np.trapezoid(integrand, x, axis=1)
    pref = np.exp(-(qz**2) * sigma2) / (qz**2 + 1e-30)
    return 2.0 * pref * half


def born_scan_1d(p: SurfaceParams1D, qz: float, qx_max: float, n_qx: int):
    """Born S_diff on a q_x grid [0, qx_max] at fixed q_z. Returns (qx, S)."""
    qx = np.linspace(0.0, qx_max, int(n_qx))
    S = sdiff_1d(qx, qz, C_of_x(p), xmax_for(p))
    return qx, S
