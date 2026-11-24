import numpy as np
import pytest

from xray_scattering.sim import growth as gr
from xray_scattering.sim.powerlaws import fit_slope


def _beta(model, **kw):
    p = gr.GrowthParams(model=model, n_real=8, **kw)
    t = gr.log_times(1e4, 36, 0.5)
    run = gr.grow(p, t)
    wq = p.omega(gr.qgrid(p.N, p.dx))
    w_lo = p.omega(np.array([2 * np.pi / (p.N * p.dx)]))[0]
    t_lo = 10 / wq.max() if wq.max() > 0 else 1.0
    t_hi = 0.1 / w_lo if w_lo > 0 else 1e4
    return fit_slope(t, run.width(), t_lo, t_hi)[0], run


def test_random_deposition_beta_half_and_flat_psd():
    beta, run = _beta("random deposition")
    assert beta == pytest.approx(0.5, abs=0.03)
    q, P = run.psd()
    assert fit_slope(q, P)[0] == pytest.approx(0.0, abs=0.1)
    # sigma^2 = D t / dx for independent columns
    assert run.width()[-1] ** 2 == pytest.approx(run.p.D * 1e4 / run.p.dx, rel=0.1)


def test_ew_beta_quarter_and_psd_minus_two():
    beta, run = _beta("Edwards-Wilkinson")
    assert beta == pytest.approx(0.25, abs=0.03)
    q, P = run.psd()
    s, _ = fit_slope(q, P, 0.05, 0.5)  # saturated range
    assert s == pytest.approx(-2.0, abs=0.15)


def test_psd_matches_analytic_spectrum():
    p = gr.GrowthParams(n_real=64)
    run = gr.grow(p, [500.0])
    q, P = run.psd()
    P_th = gr.ew_spectrum(q, 500.0, p.omega, p.D)
    assert np.median(P / P_th) == pytest.approx(1.0, abs=0.08)


def test_mullins_psd_minus_four():
    beta, run = _beta("Mullins", kappa=300.0)
    assert beta == pytest.approx(0.375, abs=0.04)
    q, P = run.psd()
    assert fit_slope(q, P, 0.1, 0.5)[0] == pytest.approx(-4.0, abs=0.2)


def test_kpz_stays_finite():
    p = gr.GrowthParams(model="KPZ", nu=2.0, lam=3.0, N=256, n_real=2)
    run = gr.grow(p, gr.log_times(500, 10, 1.0))
    assert np.isfinite(run.h).all()


def test_stack_vertical_correlation_follows_ew():
    st = gr.grow_stack(gr.StackParams(n_bilayers=40, n_real=16))
    q, xi, _ = gr.xi_perp_measured(st)
    assert fit_slope(q, xi)[0] == pytest.approx(-2.0, abs=0.15)
    qq = 0.02
    assert np.interp(qq, q, xi) == pytest.approx(1 / (st.sp.nu_mean * qq**2), rel=0.2)


def test_2d_ew_surface_has_log_height_difference():
    h = gr.ew_surface_2d(256, 4.0, t=1e6, nu=8.4, D=4.0, seed=3)
    r, g = gr.radial_g(h, 4.0)
    m = (r > 20) & (r < 200)
    # g(r) linear in ln r: a power-law fit gives a small, drifting exponent,
    # while a straight line in ln r fits to within a few per cent
    a, b = np.polyfit(np.log(r[m]), g[m], 1)
    resid = g[m] - (a * np.log(r[m]) + b)
    assert a > 0 and np.abs(resid).max() < 0.08 * g[m].max()


def test_kpz_with_zero_relaxation_is_floored_not_hung():
    import time

    sp = gr.StackParams(d_si=43, d_w=37, nu_si=0.0, nu_w=0.0, lam=4.0, n_bilayers=16, N=256, n_real=2)
    t0 = time.perf_counter()
    st = gr.grow_stack(sp)
    assert np.isfinite(st.h).all()
    assert time.perf_counter() - t0 < 20
    p = gr.GrowthParams(model="KPZ", nu=0.0, lam=4.0, N=256, n_real=2)
    assert np.isfinite(gr.grow(p, [500.0]).h).all()
