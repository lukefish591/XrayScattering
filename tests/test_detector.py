import numpy as np
import pytest

from xray_scattering.sim import detector as d

G = d.DetectorGeometry(energy_keV=8.0, distance_mm=1000.0, alpha_i_deg=0.6, beam_col=200.0, beam_row=600.0)


def test_specular_pixel():
    r = d.special_rows(G)["specular"]
    qx, qy, qz, qpar = d.pixel_q(G, G.beam_col, r)
    assert qx == pytest.approx(0, abs=1e-12)
    assert qy == pytest.approx(0, abs=1e-12)
    assert qz == pytest.approx(2 * G.k * np.sin(G.alpha_i))


def test_direct_beam_pixel():
    af, tt = d.pixel_angles(G, G.beam_col, G.beam_row)
    assert af == pytest.approx(-G.alpha_i)
    assert tt == pytest.approx(0, abs=1e-12)
    assert d.pixel_q(G, G.beam_col, G.beam_row)[2] == pytest.approx(0, abs=1e-12)


def test_horizon_and_arm():
    af, _ = d.pixel_angles(G, G.beam_col, d.special_rows(G)["horizon"])
    assert af == pytest.approx(0, abs=1e-12)
    raised = d.DetectorGeometry(**{**G.__dict__, "arm_deg": 1.2})
    r = d.special_rows(raised)["specular"]
    assert r == pytest.approx(raised.beam_row)  # arm at 2α_i puts the specular on the arm axis
    assert d.pixel_q(raised, raised.beam_col, r)[0] == pytest.approx(0, abs=1e-12)


def test_mirror_symmetry_in_columns():
    qa = d.pixel_q(G, G.beam_col + 50, 400)
    qb = d.pixel_q(G, G.beam_col - 50, 400)
    assert qa[1] == pytest.approx(-qb[1])
    assert qa[0] == pytest.approx(qb[0])
    assert qa[2] == pytest.approx(qb[2])


def test_rows_are_not_constant_qz():
    qz = d.pixel_q(G, np.array([G.beam_col, G.beam_col + 280.0]), 100)[2]
    assert qz[1] < qz[0]  # the same row reaches lower α_f off-centre


def test_small_angle_agrees_near_beam():
    cols, rows = np.array([210.0, 230.0]), np.array([560.0, 520.0])
    ex = d.pixel_q(G, cols, rows)
    sa = d.small_angle_q(G, cols, rows)
    for e, s in zip(ex[:3], sa):
        assert np.allclose(e, s, rtol=1e-3, atol=1e-7)


def test_distance_from_specular_inverts_forward_model():
    r = d.special_rows(G)["specular"]
    assert d.distance_from_specular(G.beam_row, r, G.alpha_i_deg, G.pixel_mm) == pytest.approx(G.distance_mm)


def test_remap_conserves_counts():
    img = d.synthetic_frame(G, seed=3)
    qx, qy, qz, qpar = d.pixel_q(G)
    S, N = d.remap_to_q(img, G, np.linspace(0, qpar.max() * 1.01, 60), np.linspace(qz.min() - 1e-3, qz.max() + 1e-3, 80))
    assert S.sum() == pytest.approx(img.sum())
    assert N.sum() == img.size


def test_preset_shape():
    g = G.with_preset("Pilatus 100K")
    assert d.synthetic_frame(g).shape == (195, 487)
    assert d.pixel_q(g)[0].shape == (195, 487)
