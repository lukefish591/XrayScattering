import numpy as np
import pytest

from xray_scattering.sim import growth as gr
from xray_scattering.sim import multilayer2d as ml
from xray_scattering.sim import wsi_salditt as ws


@pytest.fixture(scope="module")
def line():
    p = gr.GrowthParams(N=1024, n_real=16)
    run = gr.grow(p, [5800.0])
    return p, run


def test_specular_damping_is_debye_waller(line):
    p, run = line
    h = run.h[0]
    qz = np.linspace(0.02, 0.25, 12)
    rat = ml.specular_ratio(h[None], [1.0], qz, p.dx)
    np.testing.assert_allclose(rat, np.exp(-qz**2 * h.var()), rtol=0.15)


def test_diffuse_equals_psd_at_small_qz_sigma(line):
    p, run = line
    h = run.h[0]
    qz = np.array([0.1])
    qx, _, _, I = ml.born_map(h[None], [1.0], qz, p.dx)
    q, P = run.psd(0)
    dw = np.exp(-(qz[0] ** 2) * h.var())
    for qq in (0.01, 0.03, 0.1):
        sim = I[0, np.argmin(np.abs(qx - qq))]
        assert sim == pytest.approx(dw * np.interp(qq, q, P), rel=0.35)


@pytest.mark.parametrize("sample,paper", [("A", 0.84), ("B", 0.82), ("D", 0.70), ("E", 0.85)])
def test_parratt_first_bragg_peak_matches_paper(sample, paper):
    p = ws.WSiParams(sample=sample)
    qz = np.linspace(0.01, 0.3, 6000)
    R = ml.parratt(qz, p.layers(), p.substrate_layer())
    q1 = 2 * np.pi / p.period
    m = (qz > q1) & (qz < 1.4 * q1)  # refraction pushes the peak above 2 pi / d
    assert R[m].max() == pytest.approx(paper, abs=0.06)


def test_parratt_total_reflection_below_qc():
    sub = dict(delta=ws.OPTICS["W"]["delta"], beta=0.0, sigma=0.0)
    qc = ml.q_c(sub["delta"])
    assert ml.parratt(np.array([0.5 * qc]), [], sub)[0] == pytest.approx(1.0, abs=1e-9)
    q = np.array([5 * qc])
    assert ml.parratt(q, [], sub)[0] == pytest.approx(ml.fresnel_born(q, sub["delta"])[0], rel=0.05)


@pytest.mark.parametrize("nu,period,expect", [(5.9, 97.0, 2.0), (6.8, 88.0, 2.0)])
def test_ensemble_sheet_width_recovers_ew_exponent(nu, period, expect):
    d_si, d_w = 0.7 * period, 0.3 * period
    z0 = np.concatenate([[0], np.cumsum([d_si, d_w] * 60)])
    top = ["Si", "W"] * 60 + ["vacuum"]
    delta = {"Si": 6.5e-6, "W": 3.85e-5, "vacuum": 0.0, "sub": 7.58e-6}
    dr = [delta[a] - delta["sub" if k == 0 else top[k - 1]] for k, a in enumerate(top)]
    qx = np.geomspace(2e-3, 0.2, 40)
    qz = np.linspace(0.02, 0.45, 600)
    S = ml.ensemble_sheets(z0, dr, qx, qz, lambda q: 1 / (nu * q**2), 0.0011)
    fw = ml.sheet_widths_smooth(qx, qz, S, period, 2)
    z, used, par = ml.sheet_exponent(qx, fw, period)
    assert z == pytest.approx(expect, abs=0.15)
    assert par[1] == pytest.approx(2 * nu, rel=0.3)  # FWHM ~ 2 / xi_perp = 2 nu q^2


def test_zone_integral_follows_self_spectrum():
    st = gr.grow_stack(gr.StackParams(d_si=37, d_w=51, nu_si=4, nu_w=3, n_bilayers=20, n_real=6))
    z = st.z0[:, None, None] + st.h
    delta = {"Si": 6.5e-6, "W": 3.85e-5, "vacuum": 0.0, "sub": 7.58e-6}
    dr = [delta[a] - delta["sub" if k == 0 else st.top[k - 1]] for k, a in enumerate(st.top)]
    qx, qz, _, I = ml.born_map(z, dr, np.linspace(0.02, 0.45, 300), st.sp.dx, absorb=0.0011)
    qa, Z = ml.zone_integral(qx, qz, I, st.sp.period, 2)
    qp, P = ml.self_psd(z, dr, st.sp.dx, 0.0011)
    from xray_scattering.sim.powerlaws import fit_slope

    s_zone = fit_slope(*gr.log_bin(qa, Z, 30), 0.01, 0.1)[0]
    s_self = fit_slope(*gr.log_bin(qp, P, 30), 0.01, 0.1)[0]
    assert s_zone == pytest.approx(s_self, abs=0.3)
