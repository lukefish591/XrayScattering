"""X'Pert CSV reader and specular minus longitudinal diffuse."""

import numpy as np
import pytest

from xray_scattering.data.xpert import read_xpert_csv, true_specular

HEAD = """[Measurement conditions]
Sample identification,FePd_test
Comment - 1,"Configuration=Factory Configuration, Owner=User-1"
Anode material,Cu
K-Alpha1 wavelength,1.5405980
K-Alpha2 wavelength,1.5444260
Divergence slit,Fixed,0.19mm
Scan axis,{axis}
Scan range,0.10000,0.13000
{extra}Time per step,{t}
[Scan points]
Angle,Intensity
"""


def _write(tmp_path, name, axis, t, pts, extra=""):
    p = tmp_path / name
    p.write_text(HEAD.format(axis=axis, t=t, extra=extra)
                 + "".join(f"{a:.5f},{c:.1f}\n" for a, c in pts) + "\n")
    return p


def test_reads_rocking_scan(tmp_path):
    p = _write(tmp_path, "rock.csv", "Omega", "52.712",
               [(0.005, 205), (0.015, 193), (0.025, 216)], extra="2Theta,2.5000\n")
    s = read_xpert_csv(p)
    assert s.is_rocking and s.two_theta == 2.5
    assert s.sample == "FePd_test"
    assert s.wavelength == pytest.approx(1.540598)
    np.testing.assert_allclose(s.angle, [0.005, 0.015, 0.025])
    np.testing.assert_allclose(s.rate, np.array([205, 193, 216]) / 52.712)
    np.testing.assert_allclose(s.rate_err, np.sqrt([205, 193, 216]) / 52.712)


def test_true_specular_rescales_counting_time(tmp_path):
    tth = [0.105, 0.115, 0.125]
    spec = read_xpert_csv(_write(tmp_path, "s.csv", "2Theta-Omega", "22.000",
                                 [(a, 2200.0) for a in tth], extra="Omega offset,0.0000\n"))
    off = read_xpert_csv(_write(tmp_path, "o.csv", "2Theta-Omega", "44.000",
                                [(a, 440.0) for a in tth], extra="Omega offset,-0.1000\n"))
    assert off.omega_offset == -0.1 and off.two_theta is None
    x, y, err = true_specular(spec, off)
    np.testing.assert_allclose(y, 100.0 - 10.0)  # 2200/22 - 440/44 counts/s
    np.testing.assert_allclose(err, np.hypot(np.sqrt(2200) / 22, np.sqrt(440) / 44))
