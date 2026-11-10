"""Diagnostic scores are C(R) / (σ, ξ, h), not z RMSE. Specular is unidentified."""

from __future__ import annotations

import json
import math

import numpy as np

from xray_scattering.sim.params import MeasureParams, SurfaceParams
from xray_scattering.sim.surface import generate_surface
from xray_scattering.sim.sweep import (
    plot_report,
    run_diagnostic_sweep,
    score_locked_surface,
)


def _surface():
    return generate_surface(SurfaceParams(N=48, L=240.0, seed=1, family="self-affine"))


def _big_surface():
    return generate_surface(SurfaceParams(N=96, L=768.0, seed=1, family="self-affine"))


_IDEAL = dict(scan="inplane", n_pts=61, noise=0.0, dq=0.0, footprint=False, use_dwba=False)


def test_ideal_inplane_heightmap_recovers_parameters():
    pt = score_locked_surface(_big_surface(), MeasureParams(**_IDEAL))
    assert not pt.unidentified_xi_h
    assert pt.rel_sigma < 0.12
    assert pt.rel_xi < 0.15
    assert pt.rel_h < 0.12


def test_analytic_engine_is_self_consistent():
    # The fit model is the analytic kernel, so the analytic engine must close the loop.
    pt = score_locked_surface(_big_surface(), MeasureParams(**{**_IDEAL, "engine": "analytic"}))
    assert pt.rel_sigma < 0.02 and pt.rel_xi < 0.02 and pt.rel_h < 0.02


def test_low_incidence_makes_sigma_poorly_determined():
    # q_z σ ≪ 1: the kernel is linear in C, so σ only enters through the weak q_z trend.
    surf = _big_surface()
    good = score_locked_surface(surf, MeasureParams(**_IDEAL))
    low = score_locked_surface(surf, MeasureParams(**{**_IDEAL, "alpha_deg": 0.15}))
    assert low.rel_sigma > 0.10
    assert low.rel_sigma > 2.0 * good.rel_sigma


def test_specular_flagged_unidentified():
    surf = _big_surface()
    m = MeasureParams(scan="specular", n_pts=41, noise=0.0, dq=0.0)
    pt = score_locked_surface(surf, m)
    assert pt.unidentified_xi_h
    assert not pt.used_aux_rocking
    assert math.isnan(pt.rel_xi) and math.isnan(pt.rel_h)
    assert "unidentified" in pt.note.lower()
    assert pt.rel_sigma < 0.05  # specular does constrain σ


def test_run_diagnostic_sweep_marks_specular_and_limiter():
    surf = _surface()
    m = MeasureParams(scan="inplane", n_pts=41, noise=0.0, dq=0.0, footprint=False)
    rep = run_diagnostic_sweep(
        surf,
        measure=m,
        n_grid=5,
        axes=("qpar_max", "dq", "scan"),
        knee_thresh=0.10,
        hold_ideal=True,
    )
    scan_ax = next(a for a in rep.axes if a.axis == "scan")
    spec = next(p for p in scan_ax.points if p.value == "specular")
    assert spec.unidentified_xi_h
    assert math.isnan(spec.rel_xi)
    qax = next(a for a in rep.axes if a.axis == "qpar_max")
    assert len(qax.points) == 5
    assert rep.limiter in ("qpar_max", "dq", "scan")
    assert "illustrative" in rep.summary.lower()
    payload = rep.to_json()
    assert payload["not_z_rmse"] and payload["not_experimental_data"]
    json.dumps(payload)
    fig = plot_report(rep)
    assert fig is not None
    import matplotlib.pyplot as plt

    plt.close(fig)


def test_sweep_cli_json(tmp_path):
    from xray_scattering.sim.sweep import main

    rc = main(["--n-grid", "4", "--N", "48", "--axes", "scan", "--json"])
    assert rc == 0
