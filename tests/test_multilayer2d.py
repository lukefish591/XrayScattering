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
