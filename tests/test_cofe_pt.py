"""CoFe/Pt/CoFe/Al trilayer (Rianto et al. 2026) layer table."""

import pytest

from xray_scattering.sim import bornagain_fesi as fesi
from xray_scattering.sim import cofe_pt as c


@pytest.mark.parametrize("pt", c.PT_THICKNESSES)
def test_stack_matches_nominal_structure(pt):
    p = c.CoFePtParams(pt=pt)
    bottom_up = c.layers_top_down(p)[::-1]
    assert [l["comp"] for l in bottom_up] == ["CoFe", "Pt", "CoFe", "Al", "AlOx", "AlOx"]
    assert bottom_up[0]["d"] == pytest.approx(75, abs=2)  # CoFe 7.5 nm
    assert bottom_up[1]["d"] == pytest.approx(float(pt) * 10, abs=1.5)  # Pt d
    assert bottom_up[2]["d"] == pytest.approx(35, abs=1.5)  # CoFe 3.5 nm


@pytest.mark.parametrize("pt", c.PT_THICKNESSES)
def test_interface_widths_match_paper(pt):
    # paper: CoFe/Pt ~0.7 nm, Pt/CoFe ~0.4 nm
    bottom_up = c.layers_top_down(c.CoFePtParams(pt=pt))[::-1]
    assert bottom_up[0]["sigma"] == pytest.approx(7.0, abs=0.6)
    assert bottom_up[1]["sigma"] == pytest.approx(4.2, abs=0.7)


def test_sigma_scale_and_pt_kept_bulk():
    p = c.CoFePtParams(pt="4.2", sigma_scale=2.0)
    base = c.layers_top_down(c.CoFePtParams(pt="4.2"))
    assert [l["sigma"] for l in c.layers_top_down(p)] == pytest.approx([2 * l["sigma"] for l in base])
    pt_layer = next(l for l in base if l["comp"] == "Pt")
    assert pt_layer["delta"] == pytest.approx(c.BULK["Pt"]["delta"])
    cofe = next(l for l in base if l["comp"] == "CoFe")
    assert cofe["delta"] == pytest.approx(c.BULK["CoFe"]["delta"], rel=0.02)  # fitted density ~ bulk


def test_only_8p3_is_interpolated():
    assert [pt for pt in c.PT_THICKNESSES if not c.CoFePtParams(pt=pt).measured] == ["8.3"]


def test_bornagain_specular_runs():
    if not fesi.available():
        pytest.skip("BornAgain not installed")
    q, R = fesi.specular(c.CoFePtParams(pt="2.1"), npts=60)
    assert R[0] > 0.5 and R[-1] < 1e-3
