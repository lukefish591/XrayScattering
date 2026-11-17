"""W/Si multilayers of Salditt et al., PRB 54, 5860 (1996)."""

import math

import numpy as np
import pytest

from xray_scattering.sim import bornagain_fesi as fesi
from xray_scattering.sim import wsi_salditt as w


@pytest.mark.parametrize("s,period", [("A", 97.0), ("B", 108.9), ("C", 80.0), ("D", 88.0), ("E", 80.0)])
def test_period_and_layer_count(s, period):
    p = w.WSiParams(sample=s)
    assert p.period == pytest.approx(period, abs=0.1)
    ls = p.layers()
    n_cap = 1 if w.PAPER_VALUES[s]["cap"] else 0
    assert len(ls) == 120 + n_cap
    assert ls[n_cap]["name"] == "Si"  # top of the multilayer is always Si


def test_edwards_wilkinson_xi_perp():
    p = w.WSiParams(sample="A")
    nu = 68.5 * 8.4 / 97.0
    for q in (0.01, 0.04):
        assert w.xi_perp(p, q) == pytest.approx(1 / (nu * q**2), rel=1e-6)
    c = w.WSiParams(sample="C")
    assert w.xi_perp(c, 0.1) == pytest.approx(235.0, rel=1e-6)
    assert w.xi_perp(c, 0.2) == pytest.approx(235.0 * 2**-1.37, rel=1e-6)
    assert w.WSiParams(sample="A", paper_crosscorr=False).crosscorr_nm() is None


def test_spatial_frequency_convention():
    if not fesi.available():
        pytest.skip("BornAgain not installed")
    import bornagain as ba

    d0, f0, power = w.WSiParams(sample="D").crosscorr_nm()
    c = ba.SpatialFrequencyCrosscorrelation(d0, f0, power)
    q = 0.04  # Å^-1 -> f = q / 2 pi in 1/nm
    f = q * 10 / (2 * math.pi)
    depth_nm = -1.0 / math.log(c.crosscorrSpectrum(1.0, 1.0, 1.0, f))
    assert depth_nm * 10 == pytest.approx(w.xi_perp(w.WSiParams(sample="D"), q), rel=1e-6)


@pytest.mark.parametrize("s,paper", [("A", 84), ("B", 82), ("D", 70), ("E", 85)])
def test_first_bragg_peak_matches_paper(s, paper):
    if not fesi.available():
        pytest.skip("BornAgain not installed")
    p = w.WSiParams(sample=s)
    q, R = fesi.specular(p, npts=1200)
    qb = 2 * np.pi / p.period
    win = (q > 0.95 * qb) & (q < 1.35 * qb)
    assert 100 * R[win].max() == pytest.approx(paper, abs=4)
