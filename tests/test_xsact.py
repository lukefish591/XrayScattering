"""XSACT q-map loader: axes, orientation, NaN masking, names and metadata."""

from pathlib import Path

import numpy as np
import pytest

fabio = pytest.importorskip("fabio")

from xray_scattering.data.xsact import list_qmaps, load_qmap, parse_name  # noqa: E402

REAL = Path(__file__).resolve().parents[1] / "data" / "experimental" / "xsact_pd_cumn_2026-11"

HEADER = {
    "Dummy": "-1.5", "ExposureTime": "600", "TransmittedFlux": "28450.1", "Wavelength": "1.54189e-10",
    "Omega": "0.3", "PSize_1_init_value": "0.000172", "PSize_1": "2806623.8",
    "SampleDistance_init_value": "2.4973", "SampleDistance": "40749893359.3",
    "Center_1_init_value": "39.52", "Center_2_init_value": "608.49",
    "ImageType": "Qxy_signed_Qz", "xAxisMin": "-0.01", "xAxisStep": "0.001",
    "zAxisMax": "0.05", "zAxisStep": "0.002",
}


def _write(tmp_path, name, data):
    p = tmp_path / name
    fabio.edfimage.EdfImage(data=data.astype(np.float32), header=HEADER).write(str(p))
    return p


def test_axes_orientation_and_dummy(tmp_path):
    d = np.arange(12, dtype=float).reshape(3, 4)
    d[0, 0] = -1.5
    q = load_qmap(_write(tmp_path, "Pd_SAXS_0p3_wedge_corr.edf", d))
    assert q.I.shape == (3, 4) and np.isnan(q.I[0, 0]) and q.I[2, 3] == 11
    np.testing.assert_allclose(q.qxy, [-0.01, -0.009, -0.008, -0.007])
    np.testing.assert_allclose(q.qz, [0.05, 0.048, 0.046])  # row 0 is the top
    np.testing.assert_allclose(q.extent, (-0.0105, -0.0065, 0.045, 0.051))


def test_metadata_uses_init_values(tmp_path):
    q = load_qmap(_write(tmp_path, "CuMn_rep_SAXS_0p4_wedge_corr.edf", np.ones((2, 2))))
    assert (q.sample, q.beam, q.omega_deg) == ("CuMn", "small", 0.3)  # header Omega wins
    assert q.wavelength == pytest.approx(1.54189)
    assert q.distance_mm == pytest.approx(2497.3) and q.pixel_mm == pytest.approx(0.172)
    assert (q.beam_col, q.beam_row) == (39.52, 608.49)
    np.testing.assert_allclose(q.normalised(), 1 / 600)
    np.testing.assert_allclose(q.normalised("per_flux"), 1 / (600 * 28450.1))
    with pytest.raises(ValueError):
        q.normalised("bogus")


def test_parse_name_and_listing(tmp_path):
    assert parse_name("Pd_rep_SAXS_0p6_wedge_corr.edf") == ("Pd", "small", 0.6)
    assert parse_name("CuMn_SAXS_0p1_wedge_corr.edf") == ("CuMn", "large", 0.1)
    with pytest.raises(ValueError):
        parse_name("notes.edf")
    for n in ["Pd_SAXS_0p2_wedge_corr.edf", "Pd_SAXS_0p1_wedge_corr.edf", "CuMn_rep_SAXS_0p1_wedge_corr.edf"]:
        _write(tmp_path, n, np.ones((2, 2)))
    rows = list_qmaps(tmp_path)
    assert [(r["sample"], r["beam"], r["omega_deg"]) for r in rows] == [
        ("CuMn", "small", 0.1), ("Pd", "large", 0.1), ("Pd", "large", 0.2)]


@pytest.mark.skipif(not REAL.exists(), reason="measured maps not present")
def test_real_maps_agree_with_names():
    rows = list_qmaps(REAL)
    assert len(rows) == 26
    for r in rows:
        q = load_qmap(r["path"])
        assert q.omega_deg == pytest.approx(r["omega_deg"])
        assert q.I.shape == (635, len(q.qxy)) and q.qxy[0] < 0 < q.qxy[-1]
        # the direct beam sits at Q_z ~ 0 and is among the brightest spots (the specular can beat it)
        rowmax = np.nanmax(q.I, axis=1)
        near0 = np.abs(q.qz) < 0.002
        assert np.nanmax(rowmax[near0]) > 0.3 * np.nanmax(rowmax)


@pytest.mark.skipif(not REAL.exists(), reason="measured maps not present")
def test_stage8_geometry_reproduces_xsact_axes():
    """Header geometry through sim.detector spans XSACT's grid to within its edge mask."""
    from xray_scattering.data.xsact import detector_geometry
    from xray_scattering.sim.detector import pixel_q

    for r in list_qmaps(REAL):
        q = load_qmap(r["path"])
        _, qy, qz, qp = pixel_q(detector_geometry(q))
        s = np.sign(qy) * qp
        step = q.qxy[1] - q.qxy[0]
        # ours minus XSACT's, in bins: the frame edges beyond XSACT's are its masked edge pixels
        assert -4.5 < (s.min() - q.qxy[0]) / step <= 0
        assert 0 <= (s.max() - q.qxy[-1]) / step < 4.5
        assert abs(qz.min() - q.qz[-1]) / step < 0.5
        assert 0 <= (qz.max() - q.qz[0]) / step < 4.5
