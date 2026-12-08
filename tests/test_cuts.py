"""Line cuts and the specular / Yoneda calibration on synthetic (Q_xy, Q_z) maps."""

from pathlib import Path

import numpy as np
import pytest

from xray_scattering.data.cuts import Calibration, calibrate, critical_angle, qxy_cut, qz_cut, theta_c_deg
from xray_scattering.data.xsact import QMap


def _map(alpha_i=0.45, alpha_c=0.38, lam=1.54189):
    k = 2 * np.pi / lam
    qxy = -0.01 + 0.00028 * np.arange(300)
    qz = 0.16 - 0.00028 * np.arange(600)
    X, Z = np.meshgrid(qxy, qz)
    qs = 2 * k * np.sin(np.radians(alpha_i))
    qy = k * (np.sin(np.radians(alpha_i)) + np.sin(np.radians(alpha_c)))
    rod = np.exp(-(X / 0.002) ** 2)
    I = (1.0
         + 1e5 * rod * np.exp(-(Z / 0.0008) ** 2)          # direct beam
         + 2e4 * rod * np.exp(-((Z - qs) / 0.0008) ** 2)   # specular spike
         + 300 * np.exp(-((Z - qy) / 0.008) ** 2) * np.exp(-np.abs(X) / 0.02))  # Yoneda band
    I[:, (qxy > -0.003) & (qxy < 0.003)] = np.nan  # beamstop
    return QMap(path=Path("x.edf"), sample="Pd", beam="large", omega_deg=alpha_i - 0.07, I=I, qxy=qxy,
                qz=qz, wavelength=lam, exposure_s=600, flux=1.0, distance_mm=2497.3, pixel_mm=0.172,
                beam_col=39.5, beam_row=608.5)


def test_cuts_skip_nan_and_average():
    q = _map()
    c = qz_cut(q, -0.002, 0.002)  # inside the beamstop: all NaN
    assert np.isnan(c.I).all() and (c.n == 0).all()
    c = qz_cut(q, 0.03, 0.04)
    assert np.all(np.diff(c.x) > 0) and (c.n == 36).all()
    c = qxy_cut(q, 0.1, 0.1003)
    assert c.x.shape == q.qxy.shape and np.isnan(c.I[(q.qxy > -0.003) & (q.qxy < 0.003)]).all()


def test_calibrate_recovers_angles_with_an_offset():
    c = calibrate(_map(alpha_i=0.45, alpha_c=0.38))
    assert abs(c.qz_direct) < 3e-4
    assert c.alpha_i_deg == pytest.approx(0.45, abs=0.005)   # nominal was 0.38
    assert c.alpha_c_deg == pytest.approx(0.38, abs=0.01)


def test_critical_angle_ignores_maps_below_it():
    cals = [Calibration(0, 0, 0, ai, ac, ai) for ai, ac in
            [(0.1, 0.30), (0.2, 0.33), (0.5, 0.42), (0.6, 0.43), (0.7, 0.42)]]
    est, spread, n = critical_angle(cals)
    assert (est, n) == (0.42, 3) and spread == pytest.approx(0.0)


def test_theta_c_of_pd():
    assert theta_c_deg(12.02, 46, 106.42, 1.54189) == pytest.approx(0.468, abs=0.002)
