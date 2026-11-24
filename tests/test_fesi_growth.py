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
    keys = {"sigma", "beta", "sigma_growth", "hurst", "eta_x", "eta_z", "metal", "n_bilayers",
            "d_metal", "d_si", "d_mix_m_on_si", "d_mix_si_on_m"}
    assert set(m["MBE"]) == keys == set(m["sputtering"])
    mbe = replace(base, **m["MBE"])
    sput = replace(base, **m["sputtering"])
    assert fesi.interface_sigmas(sput)[0] > fesi.interface_sigmas(mbe)[0]
    assert sput.eta_z < mbe.eta_z
    # measured Jergel periods and stack-rms roughness
    assert mbe.period == pytest.approx(87.3)
    assert sput.period == pytest.approx(101.9)
    rms = lambda p: np.sqrt(np.mean(np.square(fesi.interface_sigmas(p))))
    assert rms(mbe) == pytest.approx(4.5, abs=0.02)
    assert rms(sput) == pytest.approx(5.0, abs=0.02)


def test_mo_stack_has_silicide_interlayers_fe_does_not():
    p = fesi.FeSiParams(metal="Mo", n_bilayers=2, d_mix_m_on_si=5.0, d_mix_si_on_m=3.0)
    names = [n for n, _ in fesi.layers_top_down(p)]
    assert names == ["Mo5Si3", "Mo", "Mo5Si3", "Si"] * 2
    assert len(fesi.interface_sigmas(p)) == len(names) + 1
    fe = replace(p, metal="Fe")
    assert [n for n, _ in fesi.layers_top_down(fe)] == ["Fe", "Si"] * 2


def test_bornagain_tab_swaps_sidebar_controls():
    if not fesi.available():
        pytest.skip("BornAgain not installed")
    import sys
    from pathlib import Path

    import panel as pn

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from app.main import make_app

    app = make_app()
    tabs = next(o for o in app.main if isinstance(o, pn.Tabs))
    lab_tabs = next(o for o in tabs[1] if isinstance(o, pn.Tabs))
    note, _, surface, lab, ba = list(app.sidebar)[:5]
    # Explore (default): its controls are inline, so the sidebar sections hide
    assert note.visible and not surface.visible and not lab.visible and not ba.visible
    tabs.active = 1
    assert not note.visible and surface.visible and lab.visible and not ba.visible
    lab_tabs.active = len(lab_tabs) - 1
    assert not surface.visible and not lab.visible and ba.visible
    lab_tabs.active = 0
    assert surface.visible and lab.visible and not ba.visible
    tabs.active = 0
    assert not surface.visible and not ba.visible


def test_angles_to_q_specular_and_shape():
    ai = np.array([0.5, 1.0, 2.0])
    af = np.array([0.5, 1.0, 2.0, 3.0])
    qx, qz = fesi.angles_to_q(ai, af)
    assert qx.shape == qz.shape == (4, 3)
    k = 2 * np.pi / fesi.WAVELENGTH
    for i in range(3):  # specular: af == ai -> qx = 0, qz = 2k sin(a)
        assert qx[i, i] == pytest.approx(0.0, abs=1e-15)
        assert qz[i, i] == pytest.approx(2 * k * np.sin(np.radians(ai[i])))
    assert qx[0, 2] > 0 > qx[3, 0]  # af < ai -> cos af > cos ai -> qx > 0
