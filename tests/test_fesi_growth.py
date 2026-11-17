"""Growth-method roughness rule for the Fe/Si multilayer (pure Python, no BornAgain needed)."""

from dataclasses import replace

import numpy as np
import pytest

from xray_scattering.sim import bornagain_fesi as fesi


def test_uniform_when_no_growth_term():
    p = fesi.FeSiParams(sigma=4.0, sigma_growth=0.0, n_bilayers=5)
    s = fesi.interface_sigmas(p)
    assert len(s) == 2 * 5 + 1
    assert np.allclose(s, 4.0)


def test_roughness_grows_toward_the_top():
    p = fesi.FeSiParams(sigma=3.0, sigma_growth=3.0, beta=0.3, n_bilayers=4)
    s = fesi.interface_sigmas(p)
    assert s[-1] == pytest.approx(3.0)  # substrate
    assert all(a > b for a, b in zip(s, s[1:]))  # top first, strictly rougher than below
    t_top = 4 * p.period
    assert s[0] == pytest.approx(np.hypot(3.0, 3.0 * (t_top / fesi.T_REF) ** 0.3))


def test_sigma_at_reference_thickness():
    p = fesi.FeSiParams(sigma=0.0, sigma_growth=2.0, beta=0.5)
    assert fesi.sigma_at(p, fesi.T_REF) == pytest.approx(2.0)
    assert fesi.sigma_at(p, 4 * fesi.T_REF) == pytest.approx(4.0)  # t**0.5


def test_sputtered_stack_rougher_and_less_conformal_than_mbe():
    base = fesi.FeSiParams()
    m = fesi.GROWTH_METHODS
    keys = {"sigma", "beta", "sigma_growth", "hurst", "eta_x", "eta_z"}
    assert set(m["MBE"]) == keys == set(m["sputtering"])
    mbe = replace(base, **m["MBE"])
    sput = replace(base, **m["sputtering"])
    assert fesi.interface_sigmas(sput)[0] > fesi.interface_sigmas(mbe)[0]
    assert sput.eta_z < mbe.eta_z
