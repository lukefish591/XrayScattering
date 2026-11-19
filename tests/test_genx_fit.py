"""GenX fit snapshots (tools/genx_export.py output) mapped onto BornAgain."""

import json
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from xray_scattering.sim import bornagain_fesi as fesi
from xray_scattering.sim import genx_fit as g


def _layer(name, d, sigma, sigma_i, delta, beta):
    return dict(name=name, d=d, sigma=sigma, sigma_i=sigma_i,
                sigma_r=float(np.sqrt(sigma**2 - min(sigma, sigma_i) ** 2)),
                dens=0.05, delta=delta, beta=beta, color=[0.5, 0.5, 0.5])


def _snapshot():
    tth = np.linspace(0.2, 4.0, 191)
    inst = dict(I0=1e7, Ibkg=2.0, res=0.01, resintrange=2.0, beamw=0.1, samplelen=10.0,
                detres=0.02, wavelength=1.54, restype="fast conv", footype="square beam", coords="2θ")
    th = np.linspace(0.01, 1.2, 60)
    return dict(
        format=g.FORMAT, source="synthetic.hgx", genx_version="test", model="genx.models.interdiff",
        fom=dict(function="log", value=0.1), wavelength=1.54, hurst=0.8, eta_x=200.0, eta_z=150.0,
        layers=[_layer("Cap", 20.0, 6.0, 4.0, 1.0e-5, 1.0e-7),  # top-down
                _layer("Pt", 100.0, 5.0, 3.0, 5.1e-5, 4.8e-6),
                _layer("CoFe", 75.0, 7.0, 0.0, 2.1e-5, 2.7e-6)],
        substrate=_layer("Sub", 0.0, 3.0, 1.0, 7.6e-6, 1.8e-7),
        ambient=_layer("Amb", 0.0, 0.0, 0.0, 0.0, 0.0),
        parameters=[],
        datasets=[
            dict(name="Specular", kind="specular", use=True, x=list(tth), y=list(np.ones_like(tth)),
                 error=list(np.ones_like(tth)), y_sim=None, instrument=inst, two_theta=list(tth)),
            dict(name="rock", kind="offspec", use=True, x=list(2 * th), y=list(np.zeros_like(th)),
                 error=list(np.ones_like(th)), y_sim=list(np.full_like(th, 100.0)), instrument=inst,
                 two_theta=list(np.full_like(th, 1.2)), theta=list(th)),
        ],
    )


@pytest.fixture
def snap_path(tmp_path):
    p = tmp_path / "fit.json"
    p.write_text(json.dumps(_snapshot()))
    return str(p)


def test_fitted_defaults_and_listing(snap_path):
    p = g.GenXFitParams.from_file(snap_path)
    assert (p.hurst, p.eta_x, p.eta_z) == (0.8, 200.0, 150.0)
    assert p.sigma_mode == "roughness" and p.sigma_scale == 1.0
    assert list(g.list_fits(Path(snap_path).parent).values()) == [snap_path]
    assert p.fitted() == p


def test_layers_keep_top_down_order_and_sigma_modes(snap_path):
    rough = g.GenXFitParams.from_file(snap_path)
    total = g.with_mode(rough, "total")
    assert [l["name"] for l in rough.layers()] == ["Cap", "Pt", "CoFe"]
    assert [l["sigma"] for l in total.layers()] == pytest.approx([6.0, 5.0, 7.0])
    assert [l["sigma"] for l in rough.layers()] == pytest.approx([np.sqrt(20), 4.0, 7.0])
    assert rough.substrate_layer()["sigma"] == pytest.approx(np.sqrt(8))
    scaled = g.GenXFitParams.from_file(snap_path, sigma_mode="total", sigma_scale=2.0)
    assert [l["sigma"] for l in scaled.layers()] == pytest.approx([12.0, 10.0, 14.0])
    assert g.stack_label(total).startswith("CoFe 75.0 / Pt 100.0 / Cap 20.0")


def test_rejects_other_json(tmp_path):
    bad = tmp_path / "x.json"
    bad.write_text(json.dumps({"format": "other"}))
    with pytest.raises(ValueError):
        g.fit(str(bad))
    assert g.list_fits(tmp_path) == {}


def test_instrument_helpers_match_genx():
    th = np.array([0.01, 0.1, 0.5, 2.0])
    f = g.square_footprint(th, 10.0, 0.1)
    assert f == pytest.approx(np.minimum(100 * np.sin(np.radians(th)), 1.0))
    assert f[-1] == 1.0
    x = np.linspace(0, 2, 201)
    y = np.where(np.abs(x - 1) < 0.005, 1.0, 0.0)
    c = g.convolute_fast(x, y, 0.05)
    assert c.sum() == pytest.approx(y.sum(), rel=1e-6)  # area kept
    assert x[np.argmax(c)] == pytest.approx(1.0)
    assert g.convolute_fast(x, y, 0.0) is not None


def test_log_fom_and_has_data(snap_path):
    assert g.log_fom([10, 100], [10, 100]) == 0.0
    assert g.log_fom([10, 100], [100, 1000]) == pytest.approx(1.0)
    dss = g.fit(snap_path)["datasets"]
    assert g.has_data(dss[0]) and not g.has_data(dss[1])


needs_ba = pytest.mark.skipif(not fesi.available(), reason="BornAgain 25 not installed")


@needs_ba
def test_builds_bornagain_sample_and_specular(snap_path):
    p = g.GenXFitParams.from_file(snap_path)
    assert fesi.build_sample(p) is not None
    ds = g.fit(snap_path)["datasets"][0]
    y = g.specular_counts(p, ds)
    assert y.shape == (len(ds["x"]),) and np.all(y > 0)
    # rough mode must not change the specular (always total sigma)
    assert g.specular_counts(g.with_mode(p, "total"), ds) == pytest.approx(y)


@needs_ba
def test_offspec_scale_fitted_to_genx_when_no_data(snap_path):
    p = g.GenXFitParams.from_file(snap_path)
    ds = g.fit(snap_path)["datasets"][1]
    y, scale, target = g.offspec_counts(p, ds, n_af=60, max_points=20)
    assert target == "GenX" and scale > 0 and y.shape == (len(ds["theta"]),)


GENX_PYTHON = os.environ.get("GENX_PYTHON", str(Path.home() / "Developer/genx/run-genx-python.sh"))


@pytest.mark.skipif(not Path(GENX_PYTHON).exists(), reason="GenX Python not installed")
def test_exporter_on_genx_example(tmp_path):
    """Export GenX's bundled X-ray example (spec_nx, Pt/Fe multilayer) and check the stack."""
    hgx = Path(GENX_PYTHON).parent / "genx" / "genx" / "examples" / "X-ray_Reflectivity.hgx"
    if not hgx.exists():
        pytest.skip("GenX example not in the checkout")
    out = tmp_path / "ex.json"
    exporter = Path(__file__).resolve().parents[1] / "tools" / "genx_export.py"
    r = subprocess.run([GENX_PYTHON, str(exporter), str(hgx), "-o", str(out)],
                       capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stderr[-2000:]
    snap = json.loads(out.read_text())
    assert snap["format"] == g.FORMAT
    names = [l["name"] for l in snap["layers"]]
    assert names[0] == "topPt" and names[-1] == "bufFe"  # top-down
    assert all(l["delta"] > 0 for l in snap["layers"])
    assert snap["hurst"] is None  # spec_nx has no lateral parameters; the app uses defaults
    assert [d["kind"] for d in snap["datasets"]] == ["specular"]
    p = g.GenXFitParams.from_file(str(out))
    assert p.hurst == 0.5 and len(p.layers()) == len(names)
