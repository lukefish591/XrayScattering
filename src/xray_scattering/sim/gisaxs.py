"""Grazing-incidence geometry, DWBA factors and the diffuse-scattering engines.

Two interchangeable engines give the incoherent diffuse term S(q∥, q_z1):

* ``heightmap``: a per-realisation phase-screen (Kirchhoff) calculation,
  F(q∥) = ∫ d²r e^{-i q_z z(r)} e^{-i q∥·r}, I = ⟨|F − ⟨F⟩|²⟩ / (A |q_z|²).
  It uses the heightmap itself, so non-Gaussian surfaces (islands, pits)
  scatter correctly and a single realisation shows speckle. With complex
  q_z1 the same expression is Renaud et al. (2009) Eq. 120 exactly.
* ``analytic``: the closed form for a Gaussian random surface,
  Eq. 120 with the Hankel transform of e^{|q_z1|² C(R)} − 1.

Averaged over realisations of a Gaussian field the two agree (tested).
Intensities are in relative units (constants dropped), but the same units in
both engines so they can be compared directly.
"""

from __future__ import annotations

from dataclasses import replace
from functools import lru_cache

import numpy as np

from xray_scattering.sim.hankel import cosine_taper, hankel0
from xray_scattering.sim.params import MeasureParams, SurfaceParams
from xray_scattering.sim.surface import Surface, generate_surface


# ----------------------------------------------------------------- optics
def wavenumber(wavelength: float) -> float:
    return 2.0 * np.pi / max(float(wavelength), 1e-6)


def refractive_index(m: MeasureParams) -> complex:
    return 1.0 - m.delta_n + 1j * m.beta_n


def critical_angle(m: MeasureParams) -> float:
    """α_c = √(2δ) in radians."""
    return float(np.sqrt(2.0 * m.delta_n))


def kz_medium(alpha, n: complex, k: float):
    """Out-of-plane wavevector inside the substrate (decaying branch)."""
    alpha = np.asarray(alpha, dtype=float)
    val = k * np.sqrt(n**2 - np.cos(alpha) ** 2 + 0j)
    return np.where(np.imag(val) < 0, -val, val)


def transmission(alpha, n: complex, k: float):
    """Fresnel amplitude transmission t and substrate k_z,1 at grazing angle α."""
    alpha = np.asarray(alpha, dtype=float)
    kz0 = k * np.sin(alpha)
    kz1 = kz_medium(alpha, n, k)
    return 2.0 * kz0 / (kz0 + kz1 + 1e-30), kz1


def reflection(alpha, n: complex, k: float):
    alpha = np.asarray(alpha, dtype=float)
    kz0 = k * np.sin(alpha)
    kz1 = kz_medium(alpha, n, k)
    return (kz0 - kz1) / (kz0 + kz1 + 1e-30), kz1


def footprint_diffuse(alpha_i, m: MeasureParams):
    """I_sc/I_0 ∝ illuminated area / beam cross-section = min(1/sinα, L_s/H)."""
    if not m.footprint:
        return np.ones_like(np.asarray(alpha_i, dtype=float))
    ratio = (m.sample_mm * 1.0e7) / max(m.beam_um * 1.0e4, 1e-9)
    return np.minimum(1.0 / np.maximum(np.sin(alpha_i), 1e-9), ratio)


def footprint_specular(alpha, m: MeasureParams):
    """Spill-over: a beam larger than the sample loses min(1, L_s sinα / H)."""
    if not m.footprint:
        return np.ones_like(np.asarray(alpha, dtype=float))
    ratio = (m.sample_mm * 1.0e7) / max(m.beam_um * 1.0e4, 1e-9)
    return np.minimum(1.0, ratio * np.sin(alpha))


def dwba_validity(alpha_i_deg: float, sigma: float, xi: float, wavelength: float) -> dict:
    """Review §5.4.6: need k_iz σ ≪ 1 and ξ k_iz²/k0 ≪ 1."""
    k = wavenumber(wavelength)
    kz = k * np.sin(np.deg2rad(alpha_i_deg))
    return {"kz_sigma": float(kz * sigma), "xi_kz2_over_k0": float(xi * kz**2 / k)}


# ------------------------------------------------------------ realisations
@lru_cache(maxsize=8)
def _extra_realisations(key: tuple, n_extra: int) -> np.ndarray:
    p = SurfaceParams(*key)
    return np.stack([generate_surface(replace(p, seed=p.seed + 7919 * (i + 1))).z for i in range(n_extra)])


def ensemble_heights(surface: Surface, n_real: int) -> np.ndarray:
    """Stack of heightmaps; index 0 is the displayed surface."""
    n_real = max(1, int(n_real))
    zs = [surface.z]
    if n_real > 1:
        zs.extend(_extra_realisations(surface.params.cache_key(), n_real - 1))
    return np.stack(zs)


@lru_cache(maxsize=16)
def _rings(N: int, dx: float):
    q1 = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    qq = np.hypot(q1[:, None], q1[None, :]).ravel()
    dq = 2.0 * np.pi / (N * dx)
    idx = np.rint(qq / dq).astype(int)
    nb = int(idx.max()) + 1
    counts = np.bincount(idx, minlength=nb).astype(float)
    qsum = np.bincount(idx, weights=qq, minlength=nb)
    qc = np.divide(qsum, counts, out=np.zeros(nb), where=counts > 0)
    return idx, counts, qc, dq


def q_resolution(surface: Surface) -> float:
    """Smallest in-plane q the periodic box can resolve, 2π/L."""
    return 2.0 * np.pi / (surface.N * surface.dx)


def phase_screen_S(zs: np.ndarray, dx: float, qz1: complex):
    """Ring-averaged incoherent S(q∥) from heightmaps (Renaud 2009 Eq. 120).

    Returns (q, S, dq). The q∥=0 pixel (coherent term) is removed by
    subtracting the mean of the phase screen.
    """
    N = zs.shape[-1]
    area = (N * dx) ** 2
    idx, counts, qc, dq = _rings(N, float(dx))
    acc = np.zeros(len(counts))
    for z in zs:
        f = np.exp(-1j * qz1 * (z - z.mean()))
        f = f - f.mean()
        P = (np.abs(np.fft.fft2(f)) ** 2 * dx**4 / area).ravel()
        acc += np.bincount(idx, weights=P, minlength=len(counts))
    S = acc / np.maximum(counts, 1.0) / len(zs) / (abs(qz1) ** 2 + 1e-30)
    ring = np.arange(len(counts))
    ok = (counts > 0) & (ring >= 1) & (ring <= N // 2)
    return qc[ok], S[ok], dq


def coherent_amplitude(zs: np.ndarray, qz: float) -> float:
    """|⟨e^{-i q_z z}⟩|², the specular (coherent) factor for any height statistics."""
    vals = [np.mean(np.exp(-1j * qz * (z - z.mean()))) for z in zs]
    return float(np.abs(np.mean(vals)) ** 2)


# --------------------------------------------------------------- analytic
def born_S_analytic(qpar, qz1: complex, C_of_R, Rmax: float, nR: int = 560):
    """Eq. 120 for a Gaussian surface. Real qz1 reduces to the Born Eq. 112."""
    R = np.linspace(0.0, Rmax, nR)
    C = np.asarray(C_of_R(R), dtype=float) * cosine_taper(R, Rmax)
    sigma2 = float(np.asarray(C_of_R(np.array([0.0]))).reshape(-1)[0])
    a = abs(qz1) ** 2 + 1e-30
    kernel = np.exp(a * C) - 1.0
    s = 2.0 * np.pi * hankel0(np.atleast_1d(qpar), R, kernel)
    return np.exp(-np.real(qz1**2) * sigma2) / a * s


# ----------------------------------------------------------- engine facade
class DiffuseEngine:
    """S(q∥, q_z1) for one surface and measurement setting."""

    def __init__(self, surface: Surface, m: MeasureParams):
        self.surface = surface
        self.m = m
        self.engine = m.engine if m.engine in ("heightmap", "analytic") else "heightmap"
        p = surface.params
        self.Rmax = max(6.0 * p.xi, 0.45 * p.L)
        self.q_res = q_resolution(surface)
        self.q_nyquist = np.pi / surface.dx
        self._zs = ensemble_heights(surface, m.n_real) if self.engine == "heightmap" else None

    def S(self, qpar, qz1: complex) -> np.ndarray:
        qpar = np.atleast_1d(np.asarray(qpar, dtype=float))
        if self.engine == "analytic":
            return np.maximum(born_S_analytic(qpar, qz1, self.surface.C_of_R, self.Rmax), 0.0)
        qc, S, _ = phase_screen_S(self._zs, self.surface.dx, qz1)
        return np.interp(qpar, qc, S)

    def resolved(self, qpar) -> np.ndarray:
        qpar = np.atleast_1d(np.asarray(qpar, dtype=float))
        if self.engine == "analytic":
            return np.ones_like(qpar, dtype=bool)
        return (qpar >= 0.9 * self.q_res) & (qpar <= self.q_nyquist)

    def rms_height(self) -> float:
        return float(np.mean([z.std() for z in ensemble_heights(self.surface, 1)]))


def line_geometry(m: MeasureParams, alpha_i_deg: float, alpha_f_deg: float | None = None):
    """Optics for one (α_i, α_f): returns dict with qz, qz1, |t_i t_f|², footprint."""
    k = wavenumber(m.wavelength)
    n = refractive_index(m)
    ai = np.deg2rad(alpha_i_deg)
    af = ai if alpha_f_deg is None else np.deg2rad(alpha_f_deg)
    qz = k * (np.sin(ai) + np.sin(af))
    foot = float(footprint_diffuse(ai, m))
    if m.use_dwba:
        ti, kzi = transmission(ai, n, k)
        tf, kzf = transmission(af, n, k)
        qz1 = complex(kzi + kzf)
        tfac = float(np.abs(ti) ** 2 * np.abs(tf) ** 2)
    else:
        qz1 = complex(qz)
        tfac = 1.0
    return {"qz": float(qz), "qz1": qz1, "tfac": tfac, "foot": foot, "k": k}


def qpar_grid(surface: Surface, m: MeasureParams, n: int) -> np.ndarray:
    """In-plane q grid starting at the box resolution, ending at qpar_max."""
    q_res = q_resolution(surface)
    q_hi = min(float(m.qpar_max), 0.9 * np.pi / surface.dx)
    q_hi = max(q_hi, 2.0 * q_res)
    if m.engine == "analytic":
        return np.linspace(0.5 * q_res, q_hi, int(n))
    return np.linspace(q_res, q_hi, int(n))
