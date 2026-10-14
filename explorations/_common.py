"""Shared helpers for illustrative surface / scattering diagrams.

Parameters are toys. They are not a user's sample or measured data.
Born intensities omit overall constants (Nb, area, flux); shapes only.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import j0, j1

PLOTS = Path(__file__).resolve().parent / "plots"


def ensure_plots() -> Path:
    PLOTS.mkdir(parents=True, exist_ok=True)
    return PLOTS


def style() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.grid": True,
            "grid.alpha": 0.25,
            "font.size": 9,
            "axes.labelsize": 10,
            "axes.titlesize": 10,
            "legend.fontsize": 8,
        }
    )


def C_self_affine(R, sigma: float, xi: float, h: float):
    return sigma**2 * np.exp(-((R / xi) ** (2.0 * h)))


def C_gaussian(R, sigma: float, xi: float):
    return C_self_affine(R, sigma, xi, h=1.0)


def C_capillary(R, B: float, xi_ir: float, a_uv: float = 1.0):
    """Log g(R) with IR cutoff ξ and UV a (Å). C(∞)=0 so a specular split exists.

    g(R)=B ln((R+a)/a) until R=ξ, then flat. σ² = g(ξ)/2.
    Prefactors A,B are conventional (PRB ch.6 note); illustrative only.
    """
    g_sat = B * np.log((xi_ir + a_uv) / a_uv)
    g = np.minimum(B * np.log((np.asarray(R) + a_uv) / a_uv), g_sat)
    sigma2 = 0.5 * g_sat
    return sigma2 - 0.5 * g, sigma2


def generate_field(C_of_R, N: int, dx: float, rng: np.random.Generator):
    x = (np.arange(N) - N // 2) * dx
    X, Y = np.meshgrid(x, x, indexing="ij")
    R = np.hypot(X, Y)
    C = np.asarray(C_of_R(R), dtype=float)
    P = np.fft.fft2(np.fft.ifftshift(C)).real
    P = np.maximum(P, 0.0)
    noise = rng.normal(size=(N, N))
    z = np.fft.ifft2(np.fft.fft2(np.fft.ifftshift(noise)) * np.sqrt(P)).real
    c0 = float(C[N // 2, N // 2])
    z *= np.sqrt(max(c0, 1e-30)) / (z.std() + 1e-15)
    return z, x


def _taper(R, Rmax: float):
    """Cosine taper on the outer 15% so a finite-R Hankel does not ring."""
    edge = 0.85 * Rmax
    w = np.ones_like(R, dtype=float)
    tail = R > edge
    w[tail] = np.cos(0.5 * np.pi * np.clip((R[tail] - edge) / (Rmax - edge + 1e-15), 0, 1)) ** 2
    return w


def radial_psd_theory(q, C_of_R, Rmax: float, nR: int = 1600):
    """P(q∥) = 2π ∫ R C(R) J0(q R) dR (Wiener–Khinchin, isotropic)."""
    R = np.linspace(0.0, Rmax, nR)
    C = np.asarray(C_of_R(R), dtype=float) * _taper(R, Rmax)
    out = np.empty_like(q, dtype=float)
    for i, qq in enumerate(q):
        out[i] = 2.0 * np.pi * np.trapezoid(R * C * j0(qq * R), R)
    return np.maximum(out, 1e-30)


def born_s_diff(qpar, qz: float, C_of_R, Rmax: float, nR: int = 1200):
    """PRB (2.28b) kernel, isotropic, overall constants dropped:

    S_diff ∝ e^{-qz²σ²}/qz² ∫ R dR J0(q∥ R) (e^{qz² C}-1)
    """
    R = np.linspace(0.0, Rmax, nR)
    C = np.asarray(C_of_R(R), dtype=float) * _taper(R, Rmax)
    sigma2 = float(np.asarray(C_of_R(np.array([0.0])))[0])
    kernel = np.exp(qz**2 * C) - 1.0
    s = np.empty_like(qpar, dtype=float)
    for i, qq in enumerate(qpar):
        s[i] = np.trapezoid(R * j0(qq * R) * kernel, R)
    pref = np.exp(-(qz**2) * sigma2) / (qz**2 + 1e-30)
    return pref * s, sigma2


def born_s_diff_qz(qz, C_of_R, Rmax: float, nR: int = 1200, qpar: float = 0.0):
    R = np.linspace(0.0, Rmax, nR)
    C = np.asarray(C_of_R(R), dtype=float) * _taper(R, Rmax)
    sigma2 = float(np.asarray(C_of_R(np.array([0.0])))[0])
    out = np.empty_like(qz, dtype=float)
    for i, qzi in enumerate(qz):
        kernel = np.exp(qzi**2 * C) - 1.0
        integ = np.trapezoid(R * j0(qpar * R) * kernel, R)
        out[i] = np.exp(-(qzi**2) * sigma2) / (qzi**2 + 1e-30) * integ
    return out, sigma2


def specular_dw(qz, sigma: float):
    """Born specular reduction e^{-qz²σ²} (multiplies smooth R_F)."""
    return np.exp(-(qz**2) * sigma**2)


def disk_form_factor(q, radius: float):
    """f(q) = 2 J1(qR)/(qR) for a disk; f(0)=1."""
    x = np.asarray(q, dtype=float) * radius
    out = np.empty_like(x, dtype=float)
    small = np.abs(x) < 1e-8
    out[small] = 1.0
    xs = x[~small]
    out[~small] = 2.0 * j1(xs) / xs
    return out


def s_hard_disk_hole(q, d: float, rho: float):
    """S(q)=1+2πρ ∫ r (g-1) J0, with g=0 for r<d and 1 after (exclusion hole).

    Not Wu's Percus–Yevick formula (Physica (13) OCR is unreadable).
    Can dip below 0 at high packing; keep η modest.
    """
    q = np.asarray(q, dtype=float)
    out = np.empty_like(q, dtype=float)
    for i, qq in enumerate(q):
        if abs(qq) < 1e-10:
            out[i] = 1.0 - np.pi * rho * d**2
        else:
            out[i] = 1.0 - 2.0 * np.pi * rho * d * j1(qq * d) / qq
    return out


def fresnel_rt(alpha, n: complex, k0: float = 1.0):
    kz0 = k0 * np.sin(alpha)
    val = k0 * np.sqrt(n**2 - np.cos(alpha) ** 2 + 0j)
    kz1 = np.where(np.imag(val) < 0, -val, val)
    R = (kz0 - kz1) / (kz0 + kz1)
    T = 2.0 * kz0 / (kz0 + kz1)
    return R, T, kz1


def save(fig, name: str) -> Path:
    ensure_plots()
    path = PLOTS / name
    fig.savefig(path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    print("saved", path)
    return path
