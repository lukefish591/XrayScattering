"""Put the X'Pert point-detector scans and the GISAXS maps on the same q axes.

The two instruments sample different parts of reciprocal space:

* X'Pert rocking curve at fixed 2theta: alpha_i = omega, alpha_f = 2theta - omega,
  q_x = k (cos alpha_f - cos alpha_i) (in the plane of incidence),
  q_z = k (sin alpha_i + sin alpha_f), nearly constant. |q_x| only reaches
  ~k (2theta)^2 / 2, a few 10^-3 Å^-1: lateral lengths of 0.2-2 µm.
* GISAXS Q_xy cut at the same Q_z: mostly q_y (out of the plane of incidence),
  from the beamstop edge (~0.003 Å^-1) to 0.12 Å^-1: 50 Å to 0.2 µm.

So the two cover neighbouring q_parallel ranges of the same roughness spectrum
(for an in-plane isotropic surface). Two caveats when joining them: the X'Pert
detector is open out of the plane, so a rocking curve integrates over q_y (a 1D
projection of the 2D spectrum; power laws are one less steep); and the
Yoneda / transmission factors differ because the angles differ.

Reflectivity: the X'Pert true specular is scaled to 1 on its total-reflection
plateau. Each GISAXS map holds both the specular spot and the direct beam
(both cut by the same beamstop strip), so their ratio over the same Q_xy band
is a reflectivity estimate at that map's alpha_i.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .cuts import Calibration
from .xpert import XpertScan, true_specular
from .xsact import QMap


@dataclass(frozen=True)
class RockingQ:
    two_theta: float
    qx: np.ndarray
    qz: np.ndarray
    rate: np.ndarray
    err: np.ndarray

    @property
    def qz_mean(self) -> float:
        return float(np.mean(self.qz))


def rocking_to_q(scan: XpertScan) -> RockingQ:
    """Angles of an omega scan to (q_x, q_z); points with alpha_i or alpha_f <= 0 dropped."""
    if not scan.is_rocking:
        raise ValueError("not a rocking (Omega) scan")
    k = 2 * np.pi / scan.wavelength
    ai = np.radians(scan.angle)
    af = np.radians(scan.two_theta) - ai
    ok = (ai > 0) & (af > 0)
    qx = k * (np.cos(af) - np.cos(ai))
    qz = k * (np.sin(ai) + np.sin(af))
    return RockingQ(scan.two_theta, qx[ok], qz[ok], scan.rate[ok], scan.rate_err[ok])


def xpert_reflectivity(spec: XpertScan, offspec: XpertScan, plateau_max_tth: float = 1.0):
    """(q_z, R, err, offset scan / same scale) with R = 1 at the plateau's maximum (2theta < plateau_max_tth)."""
    x, y, e = true_specular(spec, offspec)
    k = 2 * np.pi / spec.wavelength
    qz = 2 * k * np.sin(np.radians(x / 2))
    top = np.max(y[x < plateau_max_tth])
    off = np.interp(x, offspec.angle, offspec.rate)
    return qz, y / top, e / top, off / top


def _spot(q: QMap, qz_centre: float, half_qz: float, band: tuple[float, float], near: tuple[float, float]):
    """Spot sum over the visible rod band minus the same-sized patch of the neighbouring band."""
    zsel = np.abs(q.qz - qz_centre) <= half_qz
    rod = q.I[np.ix_(zsel, (q.qxy >= band[0]) & (q.qxy <= band[1]))]
    nb = q.I[np.ix_(zsel, (q.qxy >= near[0]) & (q.qxy <= near[1]))]
    bg = np.nanmean(nb) if np.isfinite(nb).any() else 0.0
    return float(np.nansum(rod - bg))


def gisaxs_reflectivity(q: QMap, cal: Calibration, half_qz: float = 0.0015,
                        band=(-0.006, 0.006), near=(0.006, 0.012)) -> tuple[float, float]:
    """(Q_z of the specular, specular spot / direct-beam spot) on one map.

    Both spots are measured through the same Q_xy band, so the beamstop strip
    hides the same fraction of each (if their widths match). An estimate: the
    sample can also shadow part of the direct beam.
    """
    spec = _spot(q, cal.qz_specular, half_qz, band, near)
    direct = _spot(q, cal.qz_direct, half_qz, band, near)
    return cal.qz_specular, (spec / direct if direct > 0 else np.nan)


def gisaxs_ridge_diffuse(q: QMap, cal: Calibration, half_qz: float = 0.0015,
                         band=(0.006, 0.012), direct_band=(-0.006, 0.006)) -> tuple[float, float]:
    """(Q_z of the specular, mean diffuse per bin beside it / direct-beam spot).

    At the specular Q_z the exit angle equals the incidence angle, which is
    the geometry of the X'Pert offset (longitudinal diffuse) scan. The lateral
    offset is larger here (Q_xy ~ 0.006-0.012 Å^-1, out of the plane, against
    q_x ~ 10^-4 there), so compare shapes along Q_z, not absolute values.
    """
    zsel = np.abs(q.qz - cal.qz_specular) <= half_qz
    d = q.I[np.ix_(zsel, (q.qxy >= band[0]) & (q.qxy <= band[1]))]
    direct = _spot(q, cal.qz_direct, half_qz, direct_band, band)
    return cal.qz_specular, (float(np.nanmean(d)) / direct if direct > 0 else np.nan)


def match_scale(x_ref, y_ref, x, y) -> float:
    """Factor that best overlays (x, y) on the curve (x_ref, y_ref): median log ratio where both are positive."""
    yr = np.interp(x, x_ref, y_ref, left=np.nan, right=np.nan)
    ok = np.isfinite(yr) & (yr > 0) & np.isfinite(y) & (y > 0)
    return float(np.exp(np.median(np.log(yr[ok] / y[ok])))) if ok.any() else 1.0


def map_for_qz(maps: list[tuple[QMap, Calibration]], qz: float):
    """The map whose specular is closest to ``qz`` (alpha_i ~ alpha_f, like the rocking curve's centre)."""
    inside = [(q, c) for q, c in maps if q.qz.min() <= qz <= q.qz.max()]
    if not inside:
        return None
    return min(inside, key=lambda qc: abs(qc[1].qz_specular - qz))


