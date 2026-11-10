import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from xray_scattering.sim.analysis1d import empirical_correlation_1d, invert_C_1d
from xray_scattering.sim.forward1d import born_scan_1d, sdiff_1d, xmax_for
from xray_scattering.sim.hankel import cosine_taper
from xray_scattering.sim.params import SurfaceParams1D
from xray_scattering.sim.surface1d import C_of_x, generate_profile_1d


def test_profile_variance_matches_sigma():
    p = SurfaceParams1D(family="gaussian", sigma=3.0, xi=20.0, N=256, L=1024.0, seed=2)
    prof = generate_profile_1d(p)
    assert prof.z.shape == (256,)
    assert np.isclose(prof.z.std(), 3.0, rtol=1e-9)


def test_empirical_lag0_is_sigma_squared():
    p = SurfaceParams1D(family="gaussian", sigma=4.0, xi=30.0, N=256, L=768.0, seed=5)
    prof = generate_profile_1d(p)
    lag, C_emp = empirical_correlation_1d(prof.z, prof.dx)
    assert lag[0] == 0.0
    assert np.isclose(C_emp[0], 16.0, rtol=1e-6)


def test_sdiff_small_qz_is_linear_in_C():
    # For small q_z the kernel e^{q_z² C}-1 ≈ q_z² C, so S ≈ 2 ∫_0^X cos(q x) C_taper dx.
    p = SurfaceParams1D(family="gaussian", sigma=5.0, xi=40.0)
    C = C_of_x(p)
    X = xmax_for(p)
    qz = 0.01
    qx = np.linspace(0.02, 0.1, 9)
    S = sdiff_1d(qx, qz, C, X)

    x = np.linspace(0.0, X, 4001)
    Ct = C(x) * cosine_taper(x, X)
    ref = np.array([2.0 * np.trapezoid(np.cos(q * x) * Ct, x) for q in qx])
    scale = np.max(np.abs(ref))
    assert np.max(np.abs(S - ref)) < 0.02 * scale


def test_round_trip_recovers_C_on_short_range():
    p = SurfaceParams1D(family="gaussian", sigma=4.0, xi=30.0, N=256, L=768.0, seed=3)
    qz = 0.12
    qx, S = born_scan_1d(p, qz, qx_max=0.3, n_qx=201)
    X = xmax_for(p)
    x = np.linspace(0.0, X, 200)
    C_inv = invert_C_1d(qx, S, qz, p.sigma, x, X)
    C_true = C_of_x(p)(x) * cosine_taper(x, X)
    mask = x <= 60.0
    assert np.max(np.abs(C_inv[mask] - C_true[mask])) < 0.05 * p.sigma**2


def test_profile_limits_and_large_n():
    import pytest

    p = SurfaceParams1D(family="gaussian", sigma=3.0, xi=20.0, N=1_000_000, L=768.0)
    prof = generate_profile_1d(p)
    assert prof.z.shape == (1_000_000,)
    assert np.isclose(prof.z.std(), 3.0, rtol=1e-9)
    with pytest.raises(ValueError):
        generate_profile_1d(SurfaceParams1D(N=1_000_001))
    with pytest.raises(ValueError):
        generate_profile_1d(SurfaceParams1D(N=8))
