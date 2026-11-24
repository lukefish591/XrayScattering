import numpy as np
import pytest

from xray_scattering.sim import growth as gr
from xray_scattering.sim.powerlaws import fit_slope, gamma_log_B, gamma_self_affine


def test_fit_slope_recovers_power():
    x = np.geomspace(1e-3, 1, 50)
    assert fit_slope(x, 3 * x**-1.7)[0] == pytest.approx(-1.7)
    assert np.isnan(fit_slope(x, x, 2, 3)[0])


@pytest.fixture(scope="module")
def ew_surfaces():
    hs = [gr.ew_surface_2d(512, 4.0, t=5800, nu=8.4, D=4.0, seed=s) for s in range(5)]
    sc = 7.0 / np.mean([h.std() for h in hs])
    return [h * sc for h in hs]


@pytest.mark.parametrize("qz", [0.1, 0.2, 0.3])
def test_log_correlated_surface_gamma_is_two_minus_qz2_B(ew_surfaces, qz):
    r, g = gr.radial_g(ew_surfaces[0], 4.0)
    B = gr.log_slope_B(r, g, 12, 200)
    q, S = gr.radial_average(gr.phase_screen_S(ew_surfaces, qz), 4.0)
    gamma = -fit_slope(q, S, 0.03, 0.3)[0]
    assert gamma == pytest.approx(gamma_log_B(qz, B), abs=0.12)
    assert gamma < 2.0  # below every self-affine surface


def test_self_affine_surface_gamma_is_two_plus_two_H():
    H = 0.7
    hs = [gr.self_affine_surface_2d(512, 4.0, sigma=3.0, xi=150.0, H=H, seed=s) for s in range(4)]
    q, S = gr.radial_average(gr.phase_screen_S(hs, 0.05), 4.0)  # q_z sigma = 0.15
    gamma = -fit_slope(q, S, 0.03, 0.3)[0]
    assert gamma == pytest.approx(gamma_self_affine(H), abs=0.2)
