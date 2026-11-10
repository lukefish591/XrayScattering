from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter1d

from xray_scattering.sim.correlations import correlation_function
from xray_scattering.sim.gisaxs import (
    DiffuseEngine,
    coherent_amplitude,
    ensemble_heights,
    footprint_diffuse,
    footprint_specular,
    line_geometry,
    qpar_grid,
    reflection,
    wavenumber,
)
from xray_scattering.sim.hankel import cosine_taper, hankel0
from xray_scattering.sim.params import MeasureParams, SurfaceParams
from xray_scattering.sim.surface import Surface


def specular_dw(qz, sigma: float):
    qz = np.asarray(qz, dtype=float)
    return np.exp(-(qz**2) * sigma**2)


def fresnel_rt(alpha, n: complex, k0: float = 1.0):
    alpha = np.asarray(alpha, dtype=float)
    kz0 = k0 * np.sin(alpha)
    val = k0 * np.sqrt(n**2 - np.cos(alpha) ** 2 + 0j)
    kz1 = np.where(np.imag(val) < 0, -val, val)
    R = (kz0 - kz1) / (kz0 + kz1 + 1e-30)
    T = 2.0 * kz0 / (kz0 + kz1 + 1e-30)
    return R, T, kz1


def _C_line(p: SurfaceParams, R, xi_coh: float | None):
    C = correlation_function(
        p.family, R, p.sigma, p.xi, p.h, p.B, p.xi_ir, p.a_uv
    )
    if xi_coh is not None and np.isfinite(xi_coh) and xi_coh > 0:
        C = C * np.exp(-np.asarray(R, dtype=float) / xi_coh)
    return C


def born_s_diff(qpar, qz: float, C_of_R, Rmax: float, nR: int = 800):
    """PRB (2.28b) kernel (constants dropped)."""
    R = np.linspace(0.0, Rmax, nR)
    C = np.asarray(C_of_R(R), dtype=float) * cosine_taper(R, Rmax)
    sigma2 = float(np.asarray(C_of_R(np.array([0.0]))).reshape(-1)[0])
    kernel = np.exp(qz**2 * C) - 1.0
    s = hankel0(qpar, R, kernel)
    pref = np.exp(-(qz**2) * sigma2) / (qz**2 + 1e-30)
    return pref * s, sigma2


def born_s_diff_qz(qz, C_of_R, Rmax: float, nR: int = 800, qpar: float = 0.0):
    R = np.linspace(0.0, Rmax, nR)
    C = np.asarray(C_of_R(R), dtype=float) * cosine_taper(R, Rmax)
    sigma2 = float(np.asarray(C_of_R(np.array([0.0]))).reshape(-1)[0])
    qz = np.atleast_1d(np.asarray(qz, dtype=float))
    out = np.empty_like(qz, dtype=float)
    qp = np.array([qpar], dtype=float)
    for i, qzi in enumerate(qz):
        kernel = np.exp(qzi**2 * C) - 1.0
        out[i] = hankel0(qp, R, kernel)[0] * np.exp(-(qzi**2) * sigma2) / (
            qzi**2 + 1e-30
        )
    return out, sigma2


def _convolve_resolution(x, y, dx_width: float):
    if dx_width <= 0 or len(x) < 4:
        return y
    step = float(np.mean(np.diff(x)))
    if step <= 0:
        return y
    sigma_bins = dx_width / (step * 2.355)  # FWHM → σ
    if sigma_bins < 0.15:
        return y
    return gaussian_filter1d(y, sigma=sigma_bins, mode="nearest")


def _rebin(x, y, pixel: float):
    if pixel <= 0 or len(x) < 4:
        return x, y
    lo, hi = float(x[0]), float(x[-1])
    n = max(8, int(round((hi - lo) / pixel)))
    edges = np.linspace(lo, hi, n + 1)
    centers = 0.5 * (edges[1:] + edges[:-1])
    idx = np.clip(np.digitize(x, edges) - 1, 0, n - 1)
    acc = np.zeros(n)
    w = np.zeros(n)
    np.add.at(acc, idx, y)
    np.add.at(w, idx, 1.0)
    w = np.maximum(w, 1.0)
    return centers, acc / w


@dataclass
class DetectorData:
    scan: str
    x: np.ndarray
    y: np.ndarray | None
    intensity: np.ndarray
    qpar: np.ndarray
    qz: np.ndarray
    xlabel: str
    ylabel: str
    title: str
    qz_ref: float
    resolved: np.ndarray | None = None
    meta: dict | None = None


def simulate_measurement(surface: Surface, m: MeasureParams) -> DetectorData:
    """Illustrative detector. Not a measured dataset."""
    rng = np.random.default_rng(int(m.seed) + 17)
    if m.scan == "specular":
        return _simulate_specular(surface, m, rng)
    if m.scan == "qmap":
        return _simulate_qmap(surface, m, rng)
    if m.scan == "rocking":
        return _simulate_rocking_legacy(surface, m, rng)
    return _simulate_inplane(surface, m, rng)


def _simulate_inplane(surface: Surface, m: MeasureParams, rng) -> DetectorData:
    """In-plane scan at α_i = α_f: q∥ from the in-plane exit angle 2θ_f."""
    eng = DiffuseEngine(surface, m)
    q = qpar_grid(surface, m, int(m.n_pts))
    g = line_geometry(m, m.alpha_deg)
    I = g["tfac"] * g["foot"] * eng.S(q, g["qz1"])
    I = _convolve_resolution(q, I, m.dq)
    q_b, I = _rebin(q, I, m.pixel_dq)
    res = eng.resolved(q_b)
    norm = float(np.max(I[res]) if np.any(res) else np.max(I)) + 1e-30
    k = g["k"]
    a = np.deg2rad(m.alpha_deg)
    two_theta = 2.0 * np.arcsin(np.clip(q_b / (2.0 * k * np.cos(a)), 0.0, 1.0))
    return DetectorData(
        scan="inplane",
        x=q_b,
        y=None,
        intensity=_add_noise(I / norm, m, rng),
        qpar=q_b,
        qz=np.full_like(q_b, g["qz"]),
        xlabel=r"$q_\parallel$ (Å$^{-1}$)",
        ylabel="counts (arb.)",
        title=f"In-plane scan, α_i=α_f={m.alpha_deg:g}° ({m.engine})",
        qz_ref=g["qz"],
        resolved=res,
        meta={"scale": norm, "two_theta_deg": np.rad2deg(two_theta), "q_res": eng.q_res},
    )


def _simulate_qmap(surface: Surface, m: MeasureParams, rng) -> DetectorData:
    """Fixed α_i; rows are exit angle α_f (so Yoneda sits at α_f = α_c)."""
    eng = DiffuseEngine(surface, m)
    nx, ny = 48, 32
    q = qpar_grid(surface, m, nx)
    af = np.linspace(0.05, 1.4, ny)
    img = np.empty((ny, nx))
    qz_rows = np.empty(ny)
    for j, afj in enumerate(af):
        g = line_geometry(m, m.alpha_deg, afj)
        img[j] = g["tfac"] * g["foot"] * eng.S(q, g["qz1"])
        qz_rows[j] = g["qz"]
    if m.dq > 0:
        step = float(q[1] - q[0])
        sig = max(m.dq / (step * 2.355), 0.0)
        if sig > 0.15:
            img = gaussian_filter1d(img, sigma=sig, axis=1, mode="nearest")
    res = eng.resolved(q)
    norm = float(np.max(img[:, res]) if np.any(res) else np.max(img)) + 1e-30
    QPAR, AF = np.meshgrid(q, af)
    return DetectorData(
        scan="qmap",
        x=q,
        y=af,
        intensity=_add_noise(img / norm, m, rng),
        qpar=QPAR,
        qz=np.repeat(qz_rows[:, None], nx, axis=1),
        xlabel=r"$q_\parallel$ (Å$^{-1}$)",
        ylabel=r"$\alpha_f$ (deg)",
        title=f"GISAXS q-map, α_i={m.alpha_deg:g}° ({m.engine})",
        qz_ref=float(np.median(qz_rows)),
        resolved=res,
        meta={"scale": norm, "alpha_c_deg": float(np.rad2deg(np.sqrt(2.0 * m.delta_n)))},
    )


def _simulate_specular(surface: Surface, m: MeasureParams, rng) -> DetectorData:
    """Fresnel × Névot–Croce, with the coherent factor taken from the heightmap.

    |R|² = |r_F|² · |⟨e^{-iq_z z}⟩|² · e^{-(q_z q_z1 − q_z²) σ²}. For Gaussian
    heights the last two factors combine to e^{-q_z q_z1 σ²} (Névot–Croce,
    Renaud 2009 Eq. 60). For islands/pits |⟨·⟩|² carries the sin²(q_zΔ/2) term.
    """
    k = wavenumber(m.wavelength)
    n = 1.0 - m.delta_n + 1j * m.beta_n
    qz = np.linspace(m.qz_min, m.qz_max, int(m.n_pts))
    alpha = np.arcsin(np.clip(qz / (2.0 * k), 1e-6, 0.999))
    r, kz1 = reflection(alpha, n, k)
    R0 = np.abs(r) ** 2
    qz1 = 2.0 * kz1
    if m.engine == "analytic":
        sigma2 = float(surface.params.sigma) ** 2
        chi2 = np.exp(-(qz**2) * sigma2)
    else:
        zs = ensemble_heights(surface, m.n_real)
        sigma2 = float(np.mean(zs.var(axis=(1, 2))))
        chi2 = np.array([coherent_amplitude(zs, q) for q in qz])
    nc = np.exp(-(np.real(qz * qz1) - qz**2) * sigma2)
    spec = R0 * chi2 * nc * footprint_specular(alpha, m)
    spec = _convolve_resolution(qz, spec, m.dq)
    qz_b, spec = _rebin(qz, spec, m.pixel_dq)
    return DetectorData(
        scan="specular",
        x=qz_b,
        y=None,
        intensity=_add_noise(spec, m, rng),
        qpar=np.zeros_like(qz_b),
        qz=qz_b,
        xlabel=r"$q_z$ (Å$^{-1}$)",
        ylabel=r"reflectivity $|R|^2$",
        title=f"Specular reflectivity: Fresnel × Névot–Croce ({m.engine})",
        qz_ref=float(np.median(qz_b)),
        meta={"sigma_map": float(np.sqrt(sigma2)), "q_c": float(2.0 * k * np.sqrt(2.0 * m.delta_n))},
    )


def _simulate_rocking_legacy(surface: Surface, m: MeasureParams, rng) -> DetectorData:
    """Coplanar rocking scan with the analytic kernel. Kept for comparison.

    q∥ here never exceeds ~5e-3 Å⁻¹, far below 1/ξ for any ξ the UI allows,
    so this scan cannot identify ξ or h. See docs/physics-review.md.
    """
    p = surface.params
    k = 2.0 * np.pi / max(m.wavelength, 1e-6)
    Rmax = max(6.0 * p.xi, 0.45 * p.L)
    nR = 640
    R = np.linspace(0.0, Rmax, nR)
    C = _C_line(p, R, m.xi_coh) * cosine_taper(R, Rmax)
    sigma = float(p.sigma)
    n = 1.0 - m.delta_n + 1j * m.beta_n

    def s_at(qpar, qz):
        qpar = np.atleast_1d(np.asarray(qpar, dtype=float))
        qz = float(qz)
        kernel = np.exp(qz**2 * C) - 1.0
        s = hankel0(qpar, R, kernel)
        pref = np.exp(-(qz**2) * sigma**2) / (qz**2 + 1e-30)
        return np.maximum(pref * s, 0.0)

    # rocking / transverse at fixed 2θ ≈ 2α
    two_theta = 2.0 * np.deg2rad(m.alpha_deg)
    off = np.deg2rad(np.linspace(-m.rock_range_deg, m.rock_range_deg, int(m.n_pts)))
    alpha = two_theta / 2.0 + off
    beta = two_theta / 2.0 - off
    ok = (alpha > np.deg2rad(0.03)) & (beta > np.deg2rad(0.03))
    alpha, beta = alpha[ok], beta[ok]
    qx = k * (np.cos(beta) - np.cos(alpha))
    qz = k * (np.sin(alpha) + np.sin(beta))
    qpar = np.abs(qx)
    s = np.empty_like(qpar)
    for i, (qp, qzi) in enumerate(zip(qpar, qz)):
        s[i] = s_at([qp], qzi)[0]
    if m.use_dwba:
        _, Ta, _ = fresnel_rt(alpha, n)
        _, Tb, _ = fresnel_rt(beta, n)
        s = s * (np.abs(Ta) ** 2) * (np.abs(Tb) ** 2)
    if m.footprint:
        s = s * footprint_diffuse(alpha, m)
    s = _convolve_resolution(qx, s, m.dq)
    qx_b, s = _rebin(qx, s, m.pixel_dq)
    # interpolate qz onto rebinned axis
    qz_b = np.interp(qx_b, qx, qz)
    I = _add_noise(s / (s.max() + 1e-30), m, rng)
    return DetectorData(
        scan="rocking",
        x=qx_b,
        y=None,
        intensity=I,
        qpar=np.abs(qx_b),
        qz=qz_b,
        xlabel=r"$q_x$ (Å$^{-1}$)",
        ylabel="counts (arb.)",
        title="Coplanar rocking scan (legacy, analytic)",
        qz_ref=float(np.median(qz_b)),
    )




def _add_noise(I, m: MeasureParams, rng: np.random.Generator):
    I = np.asarray(I, dtype=float)
    I = np.maximum(I, 0.0)
    if m.noise <= 0 and m.background <= 0:
        return I
    scale = max(m.counts_scale, 1.0)
    lam = np.maximum(I * scale + m.background, 1e-6)
    if m.noise <= 0:
        return lam / scale
    noisy = rng.poisson(lam * m.noise + 1e-6).astype(float)
    # if noise is a relative knob 0–1, mix poisson with noiseless
    return ((1.0 - min(m.noise, 1.0)) * (lam / scale) + min(m.noise, 1.0) * (noisy / scale))
