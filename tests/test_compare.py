"""X'Pert scans mapped to q, and GISAXS spot ratios, for the instrument comparison."""

import numpy as np
import pytest

from xray_scattering.data.compare import (
    gisaxs_reflectivity, gisaxs_ridge_diffuse, map_for_qz, match_scale, rocking_to_q, xpert_reflectivity)
from xray_scattering.data.cuts import Calibration
from xray_scattering.data.xpert import XpertScan
from xray_scattering.data.xsact import QMap

LAM = 1.540598


def _scan(axis, angle, counts, tth=None):
    return XpertScan(path=None, sample="t", scan_axis=axis, wavelength=LAM, time_per_step=2.0, two_theta=tth,
                     omega_offset=0.0, angle=np.asarray(angle, float), counts=np.asarray(counts, float))


def test_rocking_to_q_centre_and_symmetry():
    om = np.array([0.0, 0.3, 0.875, 1.45, 1.75])
    r = rocking_to_q(_scan("Omega", om, [1, 2, 3, 4, 5], tth=1.75))
    assert len(r.qx) == 3  # omega = 0 and omega = 2theta have alpha_i or alpha_f = 0
    k = 2 * np.pi / LAM
    assert r.qx[1] == pytest.approx(0.0, abs=1e-12)  # specular
    assert r.qx[0] == pytest.approx(-r.qx[2])
    assert r.qz_mean == pytest.approx(2 * k * np.sin(np.radians(0.875)), rel=1e-4)
    np.testing.assert_allclose(r.rate, [1.0, 1.5, 2.0])
    with pytest.raises(ValueError):
        rocking_to_q(_scan("2Theta-Omega", om, om))


def test_xpert_reflectivity_plateau_is_one():
    tth = np.linspace(0.1, 3.0, 30)
    spec = _scan("2Theta-Omega", tth, 1000 * np.exp(-tth) + 10)
    off = _scan("2Theta-Omega", tth, np.full_like(tth, 20.0))
    qz, R, e, o = xpert_reflectivity(spec, off)
    assert R.max() == pytest.approx(1.0) and np.all(np.diff(qz) > 0)
    np.testing.assert_allclose(o, (20 / 2) / ((1000 * np.exp(-0.1) + 10 - 20) / 2))


def _map():
    qxy = -0.012 + 0.0005 * np.arange(60)
    qz = 0.06 - 0.0005 * np.arange(140)
    X, Z = np.meshgrid(qxy, qz)
    spot = lambda z0, a: a * np.exp(-((Z - z0) / 0.0004) ** 2) * np.exp(-(X / 0.002) ** 2)
    I = 1.0 + spot(0.0, 1000.0) + spot(0.04, 50.0)  # 1.0 everywhere = flat diffuse
    I[:, np.abs(qxy) < 0.003] = np.nan
    q = QMap(path=None, sample="Pd", beam="large", omega_deg=0.3, I=I, qxy=qxy, qz=qz, wavelength=1.54189,
             exposure_s=1, flux=1, distance_mm=1, pixel_mm=1, beam_col=0, beam_row=0)
    return q, Calibration(0.0, 0.04, 0.05, 0.3, 0.4, 0.3)


def test_gisaxs_spot_ratio_and_ridge():
    q, c = _map()
    z, R = gisaxs_reflectivity(q, c)
    assert z == 0.04 and R == pytest.approx(0.05, rel=0.02)
    z, d = gisaxs_ridge_diffuse(q, c)
    direct = gisaxs_reflectivity(q, Calibration(0.0, 0.0, 0, 0, 0, 0))[1]  # spot vs itself
    assert direct == pytest.approx(1.0)
    assert d > 0


def test_match_scale_and_map_for_qz():
    x = np.linspace(0, 1, 50)
    assert match_scale(x, 3 * np.exp(-x), x[::3], np.exp(-x[::3])) == pytest.approx(3.0)
    q, c = _map()
    assert map_for_qz([(q, c)], 0.05)[0] is q and map_for_qz([(q, c)], 0.5) is None
