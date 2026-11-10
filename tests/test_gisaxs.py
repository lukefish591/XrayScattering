"""Checks against closed forms and the 2009 GISAXS review (Renaud, Lazzari, Leroy)."""

from __future__ import annotations

import numpy as np

from xray_scattering.sim.forward import simulate_measurement
from xray_scattering.sim.gisaxs import (
    DiffuseEngine,
    born_S_analytic,
    line_geometry,
    transmission,
    wavenumber,
)
from xray_scattering.sim.hankel import cosine_taper, hankel0
from xray_scattering.sim.params import MeasureParams, SurfaceParams
from xray_scattering.sim.surface import generate_surface


def _surf(**kw):
    return generate_surface(SurfaceParams(N=kw.pop("N", 192), L=kw.pop("L", 768.0), **kw))


def test_heightmap_ensemble_matches_analytic_born():
    s = _surf(seed=1)
    g = line_geometry(MeasureParams(), 0.55)
    hm = DiffuseEngine(s, MeasureParams(engine="heightmap", n_real=24))
    an = DiffuseEngine(s, MeasureParams(engine="analytic"))
    q = np.linspace(0.04, 0.25, 8)
    ratio = hm.S(q, g["qz1"]) / an.S(q, g["qz1"])
    assert np.all(np.abs(ratio - 1.0) < 0.10), ratio


def test_heightmap_matches_analytic_with_complex_qz1():
    # DWBA Eq. 120: complex q_z1 gives e^{-Re(q²)σ²} and e^{|q|²C}.
    s = _surf(seed=2)
    m = MeasureParams(use_dwba=True, alpha_deg=0.15)
    g = line_geometry(m, 0.15)
    assert abs(g["qz1"].imag) > 0  # below α_c the wave is evanescent
    hm = DiffuseEngine(s, MeasureParams(engine="heightmap", n_real=24))
    an = DiffuseEngine(s, MeasureParams(engine="analytic"))
    q = np.linspace(0.05, 0.25, 6)
    ratio = hm.S(q, g["qz1"]) / an.S(q, g["qz1"])
    assert np.all(np.abs(ratio - 1.0) < 0.15), ratio


def test_islands_reach_the_heightmap_detector_not_the_analytic_one():
    base = _surf(seed=1, N=96, L=384.0)
    isl = _surf(seed=1, N=96, L=384.0, islands=True)
    a = simulate_measurement(base, MeasureParams(engine="heightmap"))
    b = simulate_measurement(isl, MeasureParams(engine="heightmap"))
    assert np.max(np.abs(a.intensity - b.intensity)) > 0.05
    a2 = simulate_measurement(base, MeasureParams(engine="analytic"))
    b2 = simulate_measurement(isl, MeasureParams(engine="analytic"))
    assert np.allclose(a2.intensity, b2.intensity)


def test_specular_has_no_footprint_factor_for_a_large_sample():
    s = _surf(seed=1, N=96, L=384.0)
    kw = dict(scan="specular", n_pts=9, dq=0.0, qz_min=0.05, qz_max=0.2, sample_mm=1000.0)
    on = simulate_measurement(s, MeasureParams(footprint=True, **kw)).intensity
    off = simulate_measurement(s, MeasureParams(footprint=False, **kw)).intensity
    np.testing.assert_allclose(on, off, rtol=1e-9)  # review Eq. 116: no extra 1/sinα


def test_small_sample_clips_low_angle_specular():
    s = _surf(seed=1, N=96, L=384.0)
    kw = dict(scan="specular", n_pts=9, dq=0.0, qz_min=0.03, qz_max=0.2, sample_mm=5.0)
    on = simulate_measurement(s, MeasureParams(footprint=True, **kw)).intensity
    off = simulate_measurement(s, MeasureParams(footprint=False, **kw)).intensity
    assert on[0] < 0.5 * off[0]
    assert np.isclose(on[-1], off[-1], rtol=1e-6)


def test_specular_is_nevot_croce_not_debye_waller_below_critical_angle():
    s = _surf(seed=1, N=96, L=384.0)
    m = MeasureParams(
        scan="specular", n_pts=7, dq=0.0, qz_min=0.005, qz_max=0.02, footprint=False,
        beta_n=0.0, engine="analytic",
    )
    d = simulate_measurement(s, m)
    # Below q_c the wave is evanescent: roughness must not reduce the reflectivity.
    assert np.all(d.intensity > 0.97), d.intensity


def test_transmission_is_two_at_critical_angle():
    m = MeasureParams(beta_n=0.0)
    k = wavenumber(m.wavelength)
    t, _ = transmission(np.array([np.sqrt(2 * m.delta_n)]), 1 - m.delta_n + 0j, k)
    assert abs(abs(t[0]) ** 2 - 4.0) < 1e-4


def test_qmap_shows_yoneda_band_at_critical_angle():
    s = _surf(seed=1, N=96, L=384.0)
    m = MeasureParams(scan="qmap", alpha_deg=0.6, use_dwba=True, footprint=False, dq=0.0, n_real=2)
    d = simulate_measurement(s, m)
    col = d.intensity[:, 12:30].mean(axis=1)
    peak = d.y[int(np.argmax(col))]
    ac = np.rad2deg(np.sqrt(2 * m.delta_n))
    assert abs(peak - ac) < 0.08, (peak, ac)


def test_legacy_rocking_cannot_reach_inverse_correlation_length():
    s = _surf(seed=1, N=96, L=384.0)
    big = MeasureParams(scan="rocking", alpha_deg=1.2, rock_range_deg=0.8, wavelength=0.7)
    d = simulate_measurement(s, big)
    assert np.max(np.abs(d.x)) < 0.0075 < 1.0 / 120.0  # below 1/ξ for ξ = 120 Å


def test_inplane_scan_is_not_a_footprint_artifact():
    s = _surf(seed=1, N=96, L=384.0)
    on = simulate_measurement(s, MeasureParams(footprint=True, dq=0.0)).intensity
    off = simulate_measurement(s, MeasureParams(footprint=False, dq=0.0)).intensity
    np.testing.assert_allclose(on, off, rtol=1e-9)  # α_i fixed: footprint only rescales
    assert off.max() / off.min() > 20  # and the shape comes from the roughness spectrum


def test_analytic_born_reduces_to_review_eq_112_for_real_qz():
    s = generate_surface(SurfaceParams(N=48, L=384.0))
    sigma = s.params.sigma
    q = np.linspace(0.02, 0.2, 5)
    got = born_S_analytic(q, 0.08 + 0j, s.C_of_R, 400.0)
    R = np.linspace(0, 400.0, 560)
    C = s.C_of_R(R) * cosine_taper(R, 400.0)
    ref = 2 * np.pi * np.exp(-(0.08**2) * sigma**2) / 0.08**2 * hankel0(q, R, np.exp(0.08**2 * C) - 1)
    np.testing.assert_allclose(got, ref, rtol=1e-9)
