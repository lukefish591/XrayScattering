"""Line cuts and angle calibration on XSACT (Q_xy, Q_z) maps.

Cuts average the finite bins of a band (NaN bins, i.e. the wedge, beamstop and
gaps, are skipped). Errors assume each bin holds summed, solid-angle-corrected
counts (XSACT ``AveragePixels = False``), so sqrt(I) per bin; that is close to,
not exactly, Poisson.

Calibration uses small-angle geometry in the sample frame:
  direct beam   Q_z ~ 0
  specular      Q_z = 2k sin(alpha_i)
  Yoneda        Q_z = k (sin(alpha_i) + sin(alpha_c))
Q_z is set by the exit elevation above the direct beam, so the specular gives
the true incidence angle whatever omega XSACT was told.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .xsact import QMap

R_E = 2.8179403262e-5  # Å


@dataclass(frozen=True)
class Cut:
    x: np.ndarray      # the varying axis (Q_z or Q_xy), Å^-1
    I: np.ndarray      # band mean, NaN where the band is empty
    err: np.ndarray
    n: np.ndarray      # finite bins averaged


def _band_mean(I: np.ndarray, sel: np.ndarray, axis: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sub = np.take(I, np.where(sel)[0], axis=axis)
    finite = np.isfinite(sub)
    n = finite.sum(axis=axis)
    s = np.where(finite, sub, 0.0).sum(axis=axis)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(n > 0, s / n, np.nan)
        err = np.where(n > 0, np.sqrt(np.maximum(np.abs(s), 1.0)) / n, np.nan)
    return mean, err, n


def qz_cut(q: QMap, qxy_lo: float, qxy_hi: float, I: np.ndarray | None = None) -> Cut:
    """Mean over Q_xy in [qxy_lo, qxy_hi] at each Q_z (a detector / exit-angle scan). x ascending."""
    I = q.I if I is None else I
    sel = (q.qxy >= qxy_lo) & (q.qxy <= qxy_hi)
    mean, err, n = _band_mean(I, sel, axis=1)
    o = np.argsort(q.qz)
    return Cut(q.qz[o], mean[o], err[o], n[o])


def qxy_cut(q: QMap, qz_lo: float, qz_hi: float, I: np.ndarray | None = None) -> Cut:
    """Mean over Q_z in [qz_lo, qz_hi] at each Q_xy (an in-plane / off-specular cut)."""
    I = q.I if I is None else I
    sel = (q.qz >= qz_lo) & (q.qz <= qz_hi)
    mean, err, n = _band_mean(I, sel, axis=0)
    return Cut(q.qxy.copy(), mean, err, n)


def _peak(c: Cut, lo: float, hi: float, half: int = 3) -> float:
    """Intensity-weighted centre of the highest point in [lo, hi], over +-half bins."""
    m = (c.x >= lo) & (c.x <= hi) & np.isfinite(c.I)
    idx = np.where(m)[0]
    if idx.size == 0:
        return np.nan
    i = idx[np.argmax(c.I[idx])]
    j = np.arange(max(i - half, 0), min(i + half + 1, len(c.x)))
    j = j[np.isfinite(c.I[j])]
    w = np.clip(c.I[j] - np.nanmin(c.I[idx]), 0, None)
    return float(np.sum(w * c.x[j]) / np.sum(w)) if w.sum() > 0 else float(c.x[i])


def theta_c_deg(rho_g_cm3: float, f_sum: float, molar_mass: float, wavelength: float) -> float:
    """Critical angle from density, electrons (f) per formula unit and molar mass."""
    rho_e = rho_g_cm3 * 0.602214 / molar_mass * f_sum  # electrons per Å^3
    return float(np.degrees(wavelength * np.sqrt(R_E * rho_e / np.pi)))


# Bulk values (Z for f, f' ignored at Cu K-alpha; small for Pd, Cu).
TABULATED = {
    "Pd": dict(rho=12.02, f=46.0, M=106.42),
    "CuMn": dict(rho=8.9, f=0.9 * 29 + 0.1 * 25, M=0.9 * 63.546 + 0.1 * 54.938),  # assumed ~10 % Mn
}


@dataclass(frozen=True)
class Calibration:
    qz_direct: float
    qz_specular: float
    qz_yoneda: float
    alpha_i_deg: float     # from the specular
    alpha_c_deg: float     # from the Yoneda and alpha_i
    omega_deg: float       # nominal


def calibrate(q: QMap, rod_halfwidth: float = 0.006, near_band=(0.006, 0.012),
              yoneda_band=(0.012, 0.025)) -> Calibration:
    """Direct beam, specular and Yoneda positions on one map, and the angles they give.

    The specular is a sharp spike on the rod (|Q_xy| < rod_halfwidth reaches past
    the beamstop). The broad diffuse around it (Yoneda band, wings) is nearly the
    same just off the rod, so the rod cut minus the ``near_band`` cut leaves the
    spike; it is searched from 0.01 below to 0.035 above the nominal 2k sin(omega),
    since a sample can sit several hundredths of a degree off. The Yoneda is the
    maximum of a Q_z cut in ``yoneda_band``, away from the specular ridge.
    """
    k = q.k
    rod = qz_cut(q, -rod_halfwidth, rod_halfwidth)
    near = qz_cut(q, *near_band)
    qz0 = _peak(rod, -0.004, 0.004)
    spike = Cut(rod.x, rod.I - np.nan_to_num(near.I), rod.err, rod.n)
    nominal = 2 * k * np.sin(np.radians(q.omega_deg))
    qs = _peak(spike, max(nominal - 0.01, qz0 + 0.008), nominal + 0.035, half=2)
    alpha_i = np.degrees(np.arcsin((qs - qz0) / (2 * k)))
    off = qz_cut(q, *yoneda_band)
    qy = _peak(off, qz0 + 0.01, q.qz.max(), half=6)
    alpha_c = np.degrees(np.arcsin((qy - qz0) / k - np.sin(np.radians(alpha_i))))
    return Calibration(qz0, qs, qy, float(alpha_i), float(alpha_c), q.omega_deg)


def critical_angle(cals: list[Calibration], margin: float = 1.05) -> tuple[float, float, int]:
    """Median alpha_c (and its spread, count) over maps with alpha_i > margin * alpha_c.

    When the beam comes in below the critical angle the diffuse maximum moves
    below alpha_f = alpha_c, so those maps would bias the result low.
    """
    a = np.array([c.alpha_c_deg for c in cals])
    i = np.array([c.alpha_i_deg for c in cals])
    est = np.nanmedian(a)
    for _ in range(3):  # the cut depends on the estimate; it settles in one or two passes
        use = np.isfinite(a) & (i > margin * est)
        if not use.any():
            return float("nan"), float("nan"), 0
        est = float(np.median(a[use]))
    spread = float(np.median(np.abs(a[use] - est))) if use.sum() > 1 else float("nan")
    return est, spread, int(use.sum())
