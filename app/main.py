#!/usr/bin/env python3
"""Live illustrative surface + toy lab measurement (Panel).

Not experimental data. Scattering measures intensity, not phase.
"""

from __future__ import annotations

import asyncio
import json
import os
import re
import sys
import time
from functools import lru_cache
from pathlib import Path

_HERE = Path(__file__).resolve().parent
for _extra in (_HERE, _HERE / "src", _HERE.parent / "src"):
    _s = str(_extra)
    if _s not in sys.path:
        sys.path.insert(0, _s)

import matplotlib

try:
    matplotlib.use("Agg")
except Exception:
    pass
import matplotlib.pyplot as plt
import numpy as np
import panel as pn

try:
    from app.explain import explain_block, with_explain
    from app.explore import explore_tab
    from app import measured
    from app.uikit import debounced, in_pyodide
    from app.theme import (
        BANNER_CSS,
        CARD_CSS,
        MARKDOWN_CSS,
        TABLE_CSS,
        Shadcn,
        apply_mpl_style,
        card,
        install_global_css,
        section,
    )
except ImportError:  # panel serve app/main.py
    from explain import explain_block, with_explain
    from explore import explore_tab
    import measured
    from uikit import debounced, in_pyodide
    from theme import (
        BANNER_CSS,
        CARD_CSS,
        MARKDOWN_CSS,
        TABLE_CSS,
        Shadcn,
        apply_mpl_style,
        card,
        install_global_css,
        section,
    )
from xray_scattering.sim import bornagain_fesi as ba_fesi
from xray_scattering.sim import cofe_pt, genx_fit, wsi_salditt
from xray_scattering.sim.analysis import analyse, fit_surface
from xray_scattering.sim.analysis1d import empirical_correlation_1d, invert_C_1d
from xray_scattering.sim.gisaxs import dwba_validity
from xray_scattering.sim.correlations import g_of_C
from xray_scattering.sim.forward import simulate_measurement
from xray_scattering.sim.forward1d import born_scan_1d, xmax_for
from xray_scattering.sim.hankel import cosine_taper
from xray_scattering.sim.params import MeasureParams, SurfaceParams, SurfaceParams1D, params_to_json
from xray_scattering.sim.surface import generate_surface
from xray_scattering.sim.surface1d import C_of_x, generate_profile_1d
from xray_scattering.sim.sweep import AXES, plot_report, run_diagnostic_sweep

# MathJax must be loaded in the first extension() call. Bokeh ships
# bokeh-mathjax.min.js; pn.serve(..., inline=True) avoids a CDN.
_exts = ["mathjax"]
if sys.platform != "emscripten":
    _exts.append("vtk")  # rotatable 3D pane for the BornAgain tab
pn.extension(*_exts, design=Shadcn)
install_global_css()
apply_mpl_style()

BANNER = (
    "<b>Illustrative toy.</b> Not your sample and not measured data. "
    "The rebuilt map is a random-phase draw from the fitted C(R); it is not the original surface."
)
FOOTER = (
    "Illustrative masters-project toy — **not a Cardsharpener product**, "
    "not measured data, and not your sample."
)


def _sliders():
    fam = pn.widgets.Select(
        name="C(R) family",
        options=["self-affine", "gaussian", "capillary"],
        value="self-affine",
    )
    sigma = pn.widgets.FloatSlider(name="σ (Å)", start=1.0, end=12.0, step=0.25, value=5.0)
    xi = pn.widgets.FloatSlider(name="ξ (Å)", start=10.0, end=120.0, step=2.0, value=40.0)
    h = pn.widgets.FloatSlider(name="Hurst h", start=0.2, end=0.9, step=0.05, value=0.5)
    # Discrete steps: N spans two decades here. Large N is slow and memory-hungry (N² floats).
    n_opts = [48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048, 3072, 4096, 5000, 6144, 8192]
    if in_pyodide():
        n_opts = [n for n in n_opts if n <= 96]
    N = pn.widgets.DiscreteSlider(name="N (grid)", options=n_opts, value=96)
    L = pn.widgets.FloatSlider(name="L (Å)", start=192.0, end=768.0, step=32.0, value=384.0)
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000)
    reroll = pn.widgets.Button(name="Re-roll seed", button_type="primary")
    islands = pn.widgets.Checkbox(name="Add islands/pits (toy)", value=False)
    phi = pn.widgets.FloatSlider(name="φ coverage", start=0.05, end=0.45, step=0.05, value=0.25)
    delta = pn.widgets.FloatSlider(name="Δ height (Å)", start=4.0, end=24.0, step=1.0, value=12.0)
    iR = pn.widgets.FloatSlider(name="island R (Å)", start=16.0, end=80.0, step=2.0, value=36.0)
    idd = pn.widgets.FloatSlider(name="min spacing d (Å)", start=60.0, end=200.0, step=5.0, value=100.0)

    wav = pn.widgets.FloatSlider(name="λ (Å)", start=0.7, end=2.0, step=0.02, value=1.54)
    alpha = pn.widgets.FloatSlider(name="α (deg)", start=0.15, end=1.2, step=0.05, value=0.55)
    scan = pn.widgets.Select(
        name="scan", options=["inplane", "qmap", "specular", "rocking"], value="inplane"
    )
    engine = pn.widgets.Select(name="engine", options=["heightmap", "analytic"], value="heightmap")
    qpar = pn.widgets.FloatSlider(name="q∥ max (Å⁻¹)", start=0.05, end=0.6, step=0.01, value=0.25)
    nreal = pn.widgets.IntSlider(name="realisations", start=1, end=12, step=1, value=4)
    sample = pn.widgets.FloatSlider(name="sample length (mm)", start=0.5, end=50.0, step=0.5, value=10.0)
    npts = pn.widgets.IntSlider(name="detector points", start=41, end=121, step=8, value=81)
    rock = pn.widgets.FloatSlider(name="rock range (deg, legacy)", start=0.15, end=0.8, step=0.05, value=0.45)
    dq = pn.widgets.FloatSlider(name="resolution Δq (Å⁻¹)", start=0.0, end=0.02, step=0.001, value=0.002)
    xic = pn.widgets.FloatSlider(name="ξ_coh (Å, legacy)", start=80.0, end=2000.0, step=20.0, value=600.0)
    foot = pn.widgets.Checkbox(name="footprint and spill-over", value=True)
    dwba = pn.widgets.Checkbox(name="DWBA (Yoneda, in-medium q_z)", value=False)
    noise = pn.widgets.FloatSlider(name="noise mix", start=0.0, end=1.0, step=0.05, value=0.0)
    pix = pn.widgets.FloatSlider(name="pixel Δq (Å⁻¹)", start=0.0, end=0.02, step=0.001, value=0.0)
    export = pn.widgets.Button(name="Copy params JSON")
    json_box = pn.widgets.TextAreaInput(name="session params (JSON)", height=120, disabled=True)
    status = pn.pane.HTML("", stylesheets=[BANNER_CSS], sizing_mode="stretch_width", margin=(0, 0, 0, 4))
    return locals()


@lru_cache(maxsize=2)  # an 8192² surface is ~540 MB, so keep the cache small
def _surface_cached(key: tuple):
    p = SurfaceParams(
        family=key[0],
        sigma=key[1],
        xi=key[2],
        h=key[3],
        N=key[7],
        L=key[8],
        seed=key[9],
        islands=key[10],
        phi=key[11],
        delta=key[12],
        island_R=key[13],
        island_d=key[14],
    )
    return generate_surface(p)


def _fig():
    fig, ax = plt.subplots(figsize=(4.4, 3.4))
    return fig, ax


def _heatmap(z, x, title, cmap="cividis"):
    fig, ax = plt.subplots(figsize=(4.6, 3.8))
    step = max(1, z.shape[0] // 128)
    zz = z[::step, ::step]
    extent = [float(x[0]), float(x[-1]), float(x[0]), float(x[-1])]
    im = ax.imshow(zz, origin="lower", cmap=cmap, extent=extent, aspect="equal")
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_title(title, fontsize=9)
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=0.046, label="z (Å)")
    fig.tight_layout()
    return fig


@lru_cache(maxsize=4)  # a 1e6-point profile holds ~16 MB (z and x)
def _profile1d_cached(key: tuple):
    return generate_profile_1d(SurfaceParams1D(*key))


def _thin(n: int, *arrs):
    """Stride arrays down to about n points for plotting."""
    step = max(1, len(arrs[0]) // n)
    return tuple(a[::step] for a in arrs)


_debounced = debounced


def _one_d_tab(explain):
    """1D height profile z(x): C(x), Born q_x scan at fixed q_z, and inversion."""
    n_opts = [48, 64, 96, 128, 192, 256, 384, 512, 1024, 2048, 4096, 8192, 16384, 32768]
    n_opts += [65536, 131072, 262144, 524288, 1_000_000]
    if in_pyodide():
        n_opts = [n for n in n_opts if n <= 4096]
    fam = pn.widgets.Select(
        name="C(x) family",
        options=["self-affine", "gaussian", "capillary"],
        value="self-affine",
    )
    sigma = pn.widgets.FloatSlider(name="σ (Å)", start=1.0, end=12.0, step=0.25, value=5.0)
    xi = pn.widgets.FloatSlider(name="ξ (Å)", start=10.0, end=120.0, step=2.0, value=40.0)
    h = pn.widgets.FloatSlider(name="Hurst h", start=0.2, end=0.9, step=0.05, value=0.5)
    N = pn.widgets.DiscreteSlider(name="N (grid)", options=n_opts, value=96)
    L = pn.widgets.FloatSlider(name="L (Å)", start=192.0, end=768.0, step=32.0, value=384.0)
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000)
    qz = pn.widgets.FloatSlider(name="q_z (Å⁻¹)", start=0.05, end=0.22, step=0.005, value=0.12)
    qx_max = pn.widgets.FloatSlider(name="q_x max (Å⁻¹)", start=0.05, end=0.5, step=0.01, value=0.3)
    n_qx = pn.widgets.IntSlider(name="q_x points", start=41, end=161, step=8, value=105)
    widgets = [fam, sigma, xi, h, N, L, seed, qz, qx_max, n_qx]

    prof_plot = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    scan_plot = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    rec_plot = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    status = pn.pane.Markdown("", sizing_mode="stretch_width")

    def surface_params() -> SurfaceParams1D:
        return SurfaceParams1D(
            family=fam.value,
            sigma=float(sigma.value),
            xi=float(xi.value),
            h=float(h.value),
            N=int(N.value),
            L=float(L.value),
            seed=int(seed.value),
        )

    def refresh():
        t0 = time.perf_counter()
        p = surface_params()
        prof = _profile1d_cached(p.cache_key())
        C_of = C_of_x(p)
        X = xmax_for(p)
        qz_v = float(qz.value)
        qx, S = born_scan_1d(p, qz_v, float(qx_max.value), int(n_qx.value))
        x = np.linspace(0.0, X, 200)
        nlag = min(prof.z.size // 2, int(X / prof.dx) + 1)
        lag, C_emp = empirical_correlation_1d(prof.z, prof.dx, nlag=nlag)
        lag, C_emp = _thin(1000, lag, C_emp)
        C_inv = invert_C_1d(qx, S, qz_v, p.sigma, x, X)
        C_true = C_of(x) * cosine_taper(x, X)

        fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
        ax[0].plot(*_thin(4000, prof.x, prof.z), "k", lw=0.8)
        ax[0].set_xlabel("x (Å)")
        ax[0].set_ylabel("z (Å)")
        ax[0].set_title("z(x) — illustrative", fontsize=9)
        ax[1].plot(x, C_true, "k", label="C(x) theory")
        ax[1].plot(lag[lag <= X], C_emp[lag <= X], "C0--", label="C from profile")
        ax[1].set_xlabel("x (Å)")
        ax[1].set_ylabel("C(x) (Å²)")
        ax[1].legend(fontsize=7)
        fig.tight_layout()
        prof_plot.object = fig

        fig, ax = plt.subplots(figsize=(5.2, 3.4))
        peak = float(np.max(S)) + 1e-30
        ax.semilogy(qx, np.maximum(S / peak, 1e-6), "k")
        ax.set_xlabel(r"$q_x$ (Å$^{-1}$)")
        ax.set_ylabel("S_diff (arb.)")
        ax.set_title(f"Born 1D scan at q_z={qz_v:.3f} Å⁻¹ (illustrative)", fontsize=9)
        fig.tight_layout()
        scan_plot.object = fig

        fig, ax = plt.subplots(figsize=(5.6, 3.4))
        ax.plot(x, C_true, "k", lw=2, label="true C(x)")
        ax.plot(lag[lag <= X], C_emp[lag <= X], "C0--", label="C from profile")
        if np.isfinite(C_inv).any():
            ax.plot(x, C_inv, "C3:", lw=1.5, label="inverted from scan")
        ax.set_xlabel("x (Å)")
        ax.set_ylabel("C(x) (Å²)")
        ax.legend(fontsize=7)
        fig.tight_layout()
        rec_plot.object = fig

        dt = time.perf_counter() - t0
        status.object = f"**Update** {dt:.2f}s · N={p.N} · q_z={qz_v:.3f} · illustrative"

    refresh_debounced = _debounced(refresh)
    for widget in widgets:
        widget.param.watch(lambda *a, **k: refresh_debounced(), "value")

    refresh()

    controls = pn.Row(
        section("Profile (truth)", fam, sigma, xi, h, N, L, seed),
        section("Born scan", qz, qx_max, n_qx),
        sizing_mode="stretch_width",
        margin=0,
    )
    return pn.Column(
        card(
            "1D surface",
            controls,
            status,
            description=(
                "A height profile z(x), uniform in y. Born diffuse scattering along q_x at "
                "fixed q_z, the 1D analogue of the q-map. Not measured data."
            ),
            flex="1 1 100%",
        ),
        card("Profile and C(x)", prof_plot, explain("profile1d"), flex="1 1 100%"),
        card("Born scan", scan_plot, explain("sdiff1d"), flex="1 1 100%"),
        card("Recovered C(x)", rec_plot, explain("inversion1d"), flex="1 1 100%"),
        sizing_mode="stretch_width",
        margin=0,
        name="one-d-surface",
    )


@lru_cache(maxsize=8)
def _ba_specular_cached(p):
    return ba_fesi.specular(p)


@lru_cache(maxsize=6)
def _ba_offspec_cached(p, n):
    return ba_fesi.offspec(p, n=n)


GENX_EXPORTER = _HERE.parent / "tools" / "genx_export.py"
GENX_PYTHON = os.environ.get("GENX_PYTHON", str(Path.home() / "Developer" / "genx" / "run-genx-python.sh"))
GENX_MODES = {"σ_r (roughness, as GenX)": "roughness", "total σ": "total"}
_genx_off_cache: dict = {}  # (params, dataset index, file mtime) -> offspec_counts result


def _genx_offspec(p, k, compute):
    """Cached BornAgain off-specular counts for dataset k; None if not computed and compute is False."""
    key = (p, k, Path(p.file).stat().st_mtime)
    if key not in _genx_off_cache:
        if not compute:
            return None
        if len(_genx_off_cache) > 24:
            _genx_off_cache.clear()
        _genx_off_cache[key] = genx_fit.offspec_counts(p, p.snapshot["datasets"][k])
    return _genx_off_cache[key]


@lru_cache(maxsize=8)
def _genx_specular(p, k, mtime):
    return genx_fit.specular_counts(p, p.snapshot["datasets"][k])


def _bornagain_tab(explain):
    """Metal/Si (Mo or Fe) multilayer in BornAgain: live specular, off-specular map on demand.

    Returns (body, sidebar controls); controls is None when BornAgain is missing.
    """
    if not ba_fesi.available():
        note = (
            "BornAgain 25 is not installed in this Python (or this is the WebAssembly build). "
            "It has no macOS wheels on PyPI; see explorations/README.md section 7 for the "
            "source build, then `pip install` the wheel into this venv."
        )
        return pn.Column(
            card("BornAgain multilayer", pn.pane.Markdown(note), flex="1 1 100%"),
            sizing_mode="stretch_width",
            margin=0,
            name="bornagain",
        ), None

    d = ba_fesi.FeSiParams()
    MULTI, TRI, WSI = "Mo/Si growth model", "CoFe/Pt/CoFe/Al (Rianto 2026)", "W/Si (Salditt 1996)"
    GENX = "GenX fit (imported)"
    genx_fits = genx_fit.list_fits()

    def sample_options():
        return [MULTI, TRI, WSI] + ([GENX] if genx_fits else [])

    sample = pn.widgets.Select(name="sample", options=sample_options(), value=MULTI)
    genx_file = pn.widgets.Select(
        name="fit snapshot", options=genx_fits, value=next(iter(genx_fits.values()), None)
    )
    can_convert = Path(GENX_PYTHON).exists() and GENX_EXPORTER.exists() and not in_pyodide()
    genx_upload = pn.widgets.FileInput(accept=".hgx,.gx", multiple=False, visible=can_convert)
    genx_upload_help = pn.pane.Markdown(
        "Drop a fitted GenX file (.hgx) here to import it."
        if can_convert
        else (
            "To import a GenX fit, run in a terminal:  \n"
            "`~/Developer/genx/run-genx-python.sh tools/genx_export.py FIT.hgx`  \n"
            "then reload. (Upload needs GenX's Python; set `GENX_PYTHON`.)"
        ),
        sizing_mode="stretch_width", margin=(0, 5),
    )
    genx_status = pn.pane.Markdown("", sizing_mode="stretch_width", margin=(0, 5))
    genx_mode_label = pn.pane.Markdown("Diffuse σ (specular always uses total σ)", margin=(4, 5, 0, 5))
    genx_mode = pn.widgets.RadioButtonGroup(
        name="diffuse σ", options=list(GENX_MODES), value=next(iter(GENX_MODES)), button_type="default"
    )
    genx_reset = pn.widgets.Button(name="Reset h, η_x, η_z, σ scale to fitted")
    genx_compare = pn.widgets.Button(name="Compare off-specular scans", button_type="primary")
    genx_info = pn.pane.Markdown("", sizing_mode="stretch_width", margin=(0, 5))
    genx_plot = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    genx_note = pn.pane.Markdown("", sizing_mode="stretch_width")
    wsi_sample = pn.widgets.Select(
        name="W/Si sample",
        options={f"{k}: {wsi_salditt.DEPOSITION[k]}": k for k in wsi_salditt.SAMPLES},
        value="A",
    )
    paper_cc = pn.widgets.Checkbox(name="paper vertical correlation (ignores η_z)", value=True)
    wsi_info = pn.pane.Markdown("", sizing_mode="stretch_width", margin=(0, 5))
    pt = pn.widgets.Select(name="Pt spacer (nm)", options=list(cofe_pt.PT_THICKNESSES), value="2.1")
    sig_scale = pn.widgets.FloatSlider(
        name="σ scale (× fitted widths)", start=0.25, end=3.0, step=0.05, value=1.0
    )
    tri_info = pn.pane.Markdown("", sizing_mode="stretch_width", margin=(0, 5))
    sigma = pn.widgets.FloatSlider(name="σ substrate (Å)", start=0.5, end=12.0, step=0.25, value=d.sigma)
    growth = pn.widgets.Select(name="growth method", options=["uniform", *ba_fesi.GROWTH_METHODS], value="uniform")
    beta = pn.widgets.FloatSlider(name="growth exponent β", start=0.0, end=1.0, step=0.01, value=d.beta)
    sig_g = pn.widgets.FloatSlider(
        name="σ growth at 100 Å (Å)", start=0.0, end=10.0, step=0.25, value=d.sigma_growth
    )
    sig_info = pn.pane.Markdown("", sizing_mode="stretch_width", margin=(0, 5))
    h = pn.widgets.FloatSlider(name="Hurst h", start=0.1, end=1.0, step=0.05, value=d.hurst)
    eta_x = pn.widgets.DiscreteSlider(
        name="η_x in-plane (Å)", options=[100, 150, 200, 300, 500, 800, 900, 980, 1000, 1500, 1600, 2000, 3000, 10000],
        value=1000,
    )
    eta_z = pn.widgets.DiscreteSlider(
        name="η_z out-of-plane (Å)", options=[10, 30, 100, 300, 1000, 10000, 100000], value=100000
    )
    metal = pn.widgets.Select(name="metal", options=["Mo", "Fe"], value=d.metal)
    nb = pn.widgets.IntSlider(name="periods", start=2, end=50, step=1, value=d.n_bilayers)
    d_metal = pn.widgets.FloatSlider(name="Mo thickness (Å)", start=5.0, end=100.0, step=0.1, value=d.d_metal)
    d_si = pn.widgets.FloatSlider(name="Si thickness (Å)", start=5.0, end=100.0, step=0.1, value=d.d_si)
    d_mix1 = pn.widgets.FloatSlider(
        name="Mo5Si3, Mo on Si (Å)", start=0.0, end=30.0, step=0.1, value=d.d_mix_m_on_si
    )
    d_mix2 = pn.widgets.FloatSlider(
        name="Mo5Si3, Si on Mo (Å)", start=0.0, end=30.0, step=0.1, value=d.d_mix_si_on_m
    )
    res = pn.widgets.Select(name="off-spec grid", options=[30, 50, 80], value=30)
    live = pn.widgets.Checkbox(name="update off-specular live", value=True)
    map_axes = pn.widgets.RadioButtonGroup(
        name="map axes", options=["q_x–q_z", "α_i–α_f"], value="q_x–q_z", button_type="default"
    )
    run = pn.widgets.Button(name="Run off-specular", button_type="primary")
    presets = {
        "default (conformal)": dict(
            sigma=5.0, h=0.5, eta_x=1000, eta_z=100000, nb=10, metal="Mo", d_metal=40.0,
            d_si=60.0, d_mix1=0.0, d_mix2=0.0, beta=0.25, sig_g=0.0
        ),
        "uncorrelated": dict(eta_z=10),
        "partially correlated": dict(eta_z=300),
        "smooth": dict(sigma=1.5),
        "rough, short-range": dict(sigma=10.0, eta_x=200),
        "exaggerated for 3D view": dict(sigma=15.0, eta_x=300, nb=3),
    }
    preset = pn.widgets.Select(name="preset", options=list(presets), value="default (conformal)")
    reset = pn.widgets.Button(name="Reset all")
    size_nm = pn.widgets.IntSlider(name="3D patch (nm)", start=50, end=400, step=10, value=100)
    zexag = pn.widgets.IntSlider(name="vertical exaggeration (x)", start=1, end=20, step=1, value=1)
    view3d = pn.widgets.Button(name="Open BornAgain 3D window")

    spec_plot = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    off_plot = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    status = pn.pane.Markdown("", sizing_mode="stretch_width")

    def is_tri():
        return sample.value == TRI

    def is_wsi():
        return sample.value == WSI

    def is_genx():
        return sample.value == GENX and bool(genx_file.value)

    def params():
        if is_genx():
            return genx_fit.GenXFitParams(
                file=genx_file.value,
                hurst=float(h.value),
                eta_x=float(eta_x.value),
                eta_z=float(eta_z.value),
                sigma_mode=GENX_MODES[genx_mode.value],
                sigma_scale=float(sig_scale.value),
            )
        if is_wsi():
            return wsi_salditt.WSiParams(
                sample=wsi_sample.value,
                sigma_scale=float(sig_scale.value),
                hurst=float(h.value),
                eta_x=float(eta_x.value),
                eta_z=float(eta_z.value),
                paper_crosscorr=bool(paper_cc.value),
            )
        if is_tri():
            return cofe_pt.CoFePtParams(
                pt=pt.value,
                sigma_scale=float(sig_scale.value),
                hurst=float(h.value),
                eta_x=float(eta_x.value),
                eta_z=float(eta_z.value),
            )
        return ba_fesi.FeSiParams(
            sigma=float(sigma.value),
            hurst=float(h.value),
            eta_x=float(eta_x.value),
            eta_z=float(eta_z.value),
            n_bilayers=int(nb.value),
            d_metal=float(d_metal.value),
            metal=metal.value,
            d_mix_m_on_si=float(d_mix1.value),
            d_mix_si_on_m=float(d_mix2.value),
            d_si=float(d_si.value),
            beta=float(beta.value),
            sigma_growth=float(sig_g.value),
        )

    render3d = pn.pane.VTK(
        ba_fesi.vtk_window(params(), float(size_nm.value), zscale=float(zexag.value)),
        height=760, sizing_mode="stretch_width", orientation_widget=True,
    )

    def refresh_specular():
        p = params()
        if is_genx():
            p = genx_fit.with_mode(p, "total")  # interdiffusion damps the specular too
        q, R = _ba_specular_cached(p)
        fig, ax = plt.subplots(figsize=(5.6, 3.4))
        ax.semilogy(q, np.maximum(R, 1e-16), "k")
        ax.set_xlabel(r"$q_z$ (Å$^{-1}$)")
        ax.set_ylabel("R")
        ax.set_ylim(1e-12, 2)
        if is_genx():
            title = f"Specular (total σ), GenX fit: {genx_fit.stack_label(p)} (substrate → surface)"
        elif is_wsi():
            title = f"Specular, Cu Kα, sample {p.sample}: {wsi_salditt.stack_label(p)}"
        elif is_tri():
            title = f"Specular, Cu Kα, {cofe_pt.stack_label(p)} (substrate → surface)"
        else:
            title = f"Specular, {p.n_bilayers} x ({ba_fesi.stack_label(p)})"
        ax.set_title(title, fontsize=8)
        fig.tight_layout()
        spec_plot.object = fig

    def refresh_offspec(*_):
        t0 = time.perf_counter()
        p = params()
        ai, af, I = _ba_offspec_cached(p, int(res.value))
        logI = np.log10(np.maximum(I, 1e-14))
        period = getattr(p, "period", None)
        fig, ax = plt.subplots(figsize=(5.6, 4.6))
        if map_axes.value == "q_x–q_z":
            # Same data on reciprocal-space axes: Bragg sheets become horizontal bands at
            # q_z = 2 pi n / d and the specular ridge is the vertical line q_x = 0.
            qx, qz = ba_fesi.angles_to_q(ai, af)
            im = ax.pcolormesh(qx * 1e3, qz, logI, shading="nearest", vmin=-10, vmax=-1)
            ax.axvline(0.0, color="w", lw=0.6, ls="--")
            if period:
                n = 1
                while 2 * np.pi * n / period <= qz.max():
                    qn = 2 * np.pi * n / period
                    ax.axhline(qn, color="w", lw=0.6, ls=":", alpha=0.8)
                    ax.text(qx.min() * 1e3, qn, f" {n}", color="w", fontsize=7, va="bottom")
                    n += 1
                extra = f"dotted: kinematic 2πn/{period:.1f} Å (refraction shifts low orders up)"
                ttl = "Off-specular, log10 I (dashed: specular ridge, dotted: q_z = 2πn/d)"
            else:
                extra = "no periodic stack, no Bragg sheets"
                ttl = "Off-specular, log10 I (dashed: specular ridge)"
            ax.set_xlabel(r"$q_x$ ($10^{-3}$ Å$^{-1}$)")
            ax.set_ylabel(r"$q_z$ (Å$^{-1}$)")
            ax.set_title(ttl, fontsize=8)
        else:
            im = ax.pcolormesh(ai, af, logI, shading="auto", vmin=-10, vmax=-1)
            ax.plot([ai[0], ai[-1]], [ai[0], ai[-1]], "w--", lw=0.6)
            if period:
                b = ba_fesi.bragg_alpha(p)
                extra = f"Bragg α≈{b:.2f}°"
                ax.axhline(b, color="w", lw=0.5, ls=":")
                ax.axvline(b, color="w", lw=0.5, ls=":")
                ax.set_title("Off-specular, log10 I (dashed: specular, dotted: 1st Bragg)", fontsize=8)
            else:
                extra = "no periodic stack, no Bragg sheets"
                ax.set_title("Off-specular, log10 I (dashed: specular)", fontsize=8)
            ax.set_xlabel(r"$\alpha_i$ (deg)")
            ax.set_ylabel(r"$\alpha_f$ (deg)")
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.046)
        fig.tight_layout()
        off_plot.object = fig
        status.object = (
            f"**Off-specular** {time.perf_counter() - t0:.1f}s · {res.value}x{res.value} · "
            f"{extra} · illustrative"
        )

    def refresh_3d():
        try:
            render3d.object = ba_fesi.vtk_window(params(), float(size_nm.value), zscale=float(zexag.value))
        except Exception as exc:
            status.object = f"3D view unavailable: {exc}"

    knobs = (("sigma", sigma), ("h", h), ("eta_x", eta_x), ("eta_z", eta_z), ("nb", nb),
             ("metal", metal), ("d_metal", d_metal), ("d_si", d_si), ("d_mix1", d_mix1),
             ("d_mix2", d_mix2), ("beta", beta), ("sig_g", sig_g))

    def apply_growth(*_):
        if growth.value == "uniform":
            sig_g.value = 0.0
            return
        g = ba_fesi.GROWTH_METHODS[growth.value]
        for name, w in (("sigma", sigma), ("beta", beta), ("sigma_growth", sig_g),
                        ("hurst", h), ("eta_x", eta_x), ("eta_z", eta_z), ("metal", metal),
                        ("n_bilayers", nb), ("d_metal", d_metal), ("d_si", d_si),
                        ("d_mix_m_on_si", d_mix1), ("d_mix_si_on_m", d_mix2)):
            w.value = g[name]

    def on_metal(*_):
        m = metal.value
        d_metal.name = f"{m} thickness (Å)"
        has_mix = m in ba_fesi.INTERLAYER
        d_mix1.visible = d_mix2.visible = has_mix

    def show_sigmas():
        p = params()
        if is_genx():
            snap = p.snapshot
            rows = [
                f"| {l['name']} | {l['d']:.1f} | {l['sigma']:.1f} | {l['sigma_i']:.1f} | {l['sigma_r']:.1f} "
                f"| {l['delta'] * 1e6:.2f} | {l['beta'] * 1e7:.2f} |"
                for l in [snap["substrate"], *snap["layers"][::-1]]
            ]
            fom = snap["fom"].get("value")
            lam = snap["wavelength"]
            warn = (
                f"  \n**λ = {lam:g} Å differs from the app's {ba_fesi.WAVELENGTH:g} Å**: the specular and "
                "off-specular maps use the app's λ; the data comparison uses the fit's."
                if abs(lam - ba_fesi.WAVELENGTH) > 1e-3 else ""
            )
            genx_info.object = (
                "| layer (bottom up) | d (Å) | σ | σᵢ | σ_r | δ×10⁶ | β×10⁷ |\n|---|---|---|---|---|---|---|\n"
                + "\n".join(rows)
                + f"\n\n**{snap['source']}**, GenX {snap['genx_version']}, {snap['model']}, λ {lam:g} Å"
                + (f", FOM ({snap['fom']['function']}) {fom:.4g}" if fom is not None else "")
                + f".  \nFitted h {snap['hurst']:.3g}, η_x {snap['eta_x']:.4g} Å, η_z {snap['eta_z']:.4g} Å "
                "(sliders round η to whole Å). σ is GenX's total width; σ_r = √(σ² − σᵢ²) is the "
                "roughness part." + warn
            )
            return
        if is_wsi():
            v = wsi_salditt.PAPER_VALUES[p.sample]
            cap = v["cap"]
            if p.paper_crosscorr:
                vc = ", ".join(f"{wsi_salditt.xi_perp(p, q):.0f} Å at {q:g}" for q in (0.01, 0.04, 0.1))
                cc = f"Vertical correlation ξ⊥(q∥ Å⁻¹): {vc}."
            else:
                cc = f"Vertical correlation: η_z = {p.eta_z:g} Å at every q∥."
            wsi_info.object = (
                f"**{wsi_salditt.stack_label(p)}**, period {p.period:.1f} Å  \n"
                f"σ_Si {v['sig_si'] * p.sigma_scale:.1f} Å, σ_W {v['sig_w'] * p.sigma_scale:.1f} Å"
                + (f", SiO2 cap σ {cap[2] * p.sigma_scale:.1f} Å" if cap else "")
                + f"  \nPaper: h {v['hurst']}, ξ {v['xi']} Å. {cc}"
            )
            return
        if is_tri():
            ls = cofe_pt.layers_top_down(p)[::-1]
            sub_ = cofe_pt.substrate(p)
            rows = [f"| substrate | | {sub_['sigma']:.1f} |"] + [
                f"| {l['name']} | {l['d']:g} | {l['sigma']:.1f} |" for l in ls
            ]
            src = (
                "Fitted to the authors' published SLD profile."
                if p.measured
                else "No reflectivity for 8.3 nm: mean of the other four samples, Pt 83 Å."
            )
            tri_info.object = (
                "| layer (bottom up) | d (Å) | σ top (Å) |\n|---|---|---|\n"
                + "\n".join(rows)
                + f"\n\n{src} Hurst h, η_x and η_z are not published; set them below."
            )
            return
        s = ba_fesi.interface_sigmas(p)
        sig_info.object = f"σ per interface: substrate {s[-1]:.1f} Å → top {s[0]:.1f} Å"

    def apply_preset(*_):
        growth.value = "uniform"  # presets describe uniform stacks
        vals = {**presets["default (conformal)"], **presets[preset.value]}
        for name, w in knobs:
            if name in vals:
                w.value = vals[name]

    def reset_all(*_):
        preset.value = "default (conformal)"
        growth.value = "uniform"
        for name, w in knobs:
            w.value = presets["default (conformal)"][name]

    def open_window(*_):
        try:
            ba_fesi.sample_3d(params(), float(size_nm.value), 0, window_size=(1100, 800),
                              elevation=15, azimuth=30)
        except Exception as exc:
            status.object = f"3D window unavailable: {exc}"

    def refresh_genx(compute=False):
        """Measured data, GenX's fit and BornAgain per dataset. Off-specular only when computed."""
        if not is_genx():
            return
        t0 = time.perf_counter()
        p = params()
        dss = p.snapshot["datasets"]
        mtime = Path(p.file).stat().st_mtime
        ncol = 2 if len(dss) > 1 else 1
        nrow = -(-len(dss) // ncol)
        fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 3.1 * nrow), squeeze=False)
        pending = []
        for k, ds in enumerate(dss):
            ax = axes.flat[k]
            spec = ds["kind"] == "specular"
            x = np.asarray(ds["two_theta"] if spec else ds["theta"], float)
            data = genx_fit.has_data(ds)
            if data:
                ax.semilogy(x, np.maximum(ds["y"], 1e-3), ".", ms=2.5, color="0.45", label="data")
            if ds.get("y_sim"):
                ax.semilogy(x, ds["y_sim"], "--", lw=1.0, color="tab:orange", label="GenX fit")
            note = ""
            if spec:
                y_ba = _genx_specular(genx_fit.with_mode(p, "total"), k, mtime)
            else:
                got = _genx_offspec(p, k, compute)
                y_ba = None if got is None else got[0]
                if got is None:
                    pending.append(ds["name"])
                else:
                    note = f", diffuse ×{got[1]:.2g} fitted to {got[2]}"
            if y_ba is not None:
                ax.semilogy(x, np.maximum(y_ba, 1e-3), "-", lw=1.2, color="tab:blue", label="BornAgain")
                ref = ds["y"] if data else ds.get("y_sim")
                if ref is not None:
                    note = f"BA {genx_fit.log_fom(ref, y_ba):.3f}" + (
                        f", GenX {genx_fit.log_fom(ds['y'], ds['y_sim']):.3f}" if data and ds.get("y_sim") else ""
                    ) + note
            label = ds["name"] + ("" if data else " (simulation only)")
            ax.set_title(f"{label}\n" + (f"mean |Δlog₁₀| vs {'data' if data else 'GenX'}: {note}" if note else
                                        "press Compare off-specular scans"), fontsize=8)
            ax.set_xlabel("2θ (deg)" if spec else "θ = α_i (deg)", fontsize=8)
            ax.set_ylabel("counts", fontsize=8)
            ax.tick_params(labelsize=7)
            if k == 0:
                ax.legend(fontsize=7)
        for ax in list(axes.flat)[len(dss):]:
            ax.set_visible(False)
        fig.tight_layout()
        genx_plot.object = fig
        mode = "total σ" if p.sigma_mode == "total" else "σ_r"
        genx_note.object = (
            f"BornAgain with the GenX stack: specular with total σ, diffuse with {mode}, "
            f"h {p.hurst:.2f}, η_x {p.eta_x:g} Å, η_z {p.eta_z:g} Å, σ ×{p.sigma_scale:g}. "
            f"Instrument (I0, background, resolution, footprint) as GenX recorded it per scan. "
            + (f"Off-specular not computed yet for: {', '.join(pending)}. " if pending else "")
            + f"{time.perf_counter() - t0:.1f}s"
        )

    def compare_offspec(*_):
        genx_note.object = "Computing BornAgain off-specular scans (a few seconds each)…"
        refresh_genx(compute=True)

    def set_discrete(w, v):
        v = int(round(v))
        if v not in w.options:
            w.options = sorted({*w.options, v})
        w.value = v

    def apply_genx_fitted(*_):
        if not is_genx():
            return
        f = genx_fit.GenXFitParams.from_file(genx_file.value)
        h.value = round(min(max(f.hurst, h.start), h.end), 2)
        set_discrete(eta_x, f.eta_x)
        set_discrete(eta_z, f.eta_z)
        sig_scale.value = 1.0

    def refresh_fit_list(select=None):
        nonlocal genx_fits
        genx_fits = genx_fit.list_fits()
        genx_file.options = genx_fits
        if select in genx_fits.values():
            genx_file.value = select
        sample.options = sample_options()

    async def on_upload(*_):
        if not genx_upload.value:
            return
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", genx_upload.filename or "fit.hgx").strip("_") or "fit.hgx"
        updir = genx_fit.FITS_DIR / "uploads"
        updir.mkdir(parents=True, exist_ok=True)
        src = updir / name
        src.write_bytes(genx_upload.value)
        out = genx_fit.FITS_DIR / f"{Path(name).stem}.json"
        genx_status.object = f"Converting **{name}** with GenX…"
        proc = await asyncio.create_subprocess_exec(
            GENX_PYTHON, str(GENX_EXPORTER), str(src), "-o", str(out),
            stdout=asyncio.subprocess.PIPE, stderr=asyncio.subprocess.PIPE,
        )
        try:
            so, se = await asyncio.wait_for(proc.communicate(), timeout=180)
        except asyncio.TimeoutError:
            proc.kill()
            genx_status.object = f"GenX conversion of **{name}** timed out after 180 s."
            return
        if proc.returncode != 0:
            lines = [l for l in se.decode(errors="replace").splitlines() if "DEBUG" not in l][-12:]
            genx_status.object = f"GenX could not convert **{name}**:\n```\n" + "\n".join(lines) + "\n```"
            return
        refresh_fit_list(select=str(out))
        genx_status.object = f"Imported **{name}**."
        if sample.value == GENX:
            apply_genx_fitted()
        else:
            sample.value = GENX

    spec_debounced = _debounced(refresh_specular)
    r3d_debounced = _debounced(refresh_3d)
    genx_debounced = _debounced(lambda: refresh_genx())
    off_debounced = _debounced(lambda: live.value and refresh_offspec())
    for widget in (sigma, h, eta_x, eta_z, nb, metal, d_metal, d_si, d_mix1, d_mix2, beta, sig_g,
                   sample, pt, sig_scale, wsi_sample, paper_cc, genx_file, genx_mode):
        widget.param.watch(lambda *a, **k: show_sigmas(), "value")
        widget.param.watch(lambda *a, **k: spec_debounced(), "value")
        widget.param.watch(lambda *a, **k: off_debounced(), "value")
        widget.param.watch(lambda *a, **k: r3d_debounced(), "value")
        widget.param.watch(lambda *a, **k: genx_debounced(), "value")
    for widget in (size_nm, zexag):
        widget.param.watch(lambda *a, **k: r3d_debounced(), "value")
    preset.param.watch(apply_preset, "value")
    growth.param.watch(apply_growth, "value")
    metal.param.watch(on_metal, "value")
    reset.on_click(reset_all)
    view3d.on_click(open_window)
    res.param.watch(lambda *a, **k: off_debounced(), "value")
    map_axes.param.watch(lambda *a, **k: refresh_offspec(), "value")  # replot only; result is cached
    run.on_click(refresh_offspec)
    genx_compare.on_click(compare_offspec)
    genx_reset.on_click(apply_genx_fitted)
    genx_file.param.watch(apply_genx_fitted, "value")
    genx_upload.param.watch(on_upload, "value")

    show_sigmas()
    refresh_specular()
    refresh_offspec()
    refresh_3d()

    # Lives in the app sidebar, shown in place of the surface controls on this tab.
    multi_only = [
        section("Growth", growth, beta, sig_g, sig_info),
        section("Stack", metal, nb, d_metal, d_si, d_mix1, d_mix2),
        sigma, preset, reset,
    ]
    tri_section = section("Paper sample", pt, tri_info)
    wsi_section = section("Paper sample", wsi_sample, paper_cc, wsi_info)
    genx_section = section(
        "GenX fit", genx_file, genx_mode_label, genx_mode, genx_reset, genx_compare, genx_info
    )
    import_section = section("Import GenX fit", genx_upload_help, genx_upload, genx_status)
    scale_row = pn.Column(sig_scale, sizing_mode="stretch_width", margin=0)
    genx_card = card(
        "GenX fit: data vs BornAgain",
        genx_note,
        genx_plot,
        explain("genx"),
        description=(
            "Your measured scans, GenX's fit (dashed) and BornAgain run on the same fitted stack "
            "and instrument (solid). Specular updates live; off-specular scans run on demand."
        ),
        flex="1 1 100%",
    )

    def apply_wsi_paper(*_):
        if is_wsi():
            v = wsi_salditt.PAPER_VALUES[wsi_sample.value]
            h.value, eta_x.value = v["hurst"], v["xi"]

    def on_sample(*_):
        tri, wsi, gx = is_tri(), is_wsi(), is_genx()
        tri_section.visible = tri
        wsi_section.visible = wsi
        genx_section.visible = gx
        genx_card.visible = gx
        scale_row.visible = tri or wsi or gx
        for w in multi_only:
            w.visible = not (tri or wsi or gx)
        apply_wsi_paper()
        apply_genx_fitted()

    wsi_sample.param.watch(apply_wsi_paper, "value")

    sample.param.watch(on_sample, "value")
    on_sample()

    controls = pn.Column(
        section("Sample", sample),
        tri_section,
        wsi_section,
        genx_section,
        scale_row,
        multi_only[0],
        section("Roughness", sigma, h, eta_x, eta_z),
        multi_only[1],
        section("Presets and 3D", preset, reset, size_nm, zexag, view3d),
        section("Off-specular", map_axes, res, live, run),
        import_section,
        sizing_mode="stretch_width",
        margin=0,
        visible=False,
    )
    body = pn.Column(
        card(
            "BornAgain multilayer",
            status,
            description=(
                "Full DWBA with per-interface roughness and out-of-plane correlation. "
                "Pick the Mo/Si growth model, the CoFe/Pt/CoFe/Al sample of Rianto et al. (2026), "
                "the W/Si multilayers of Salditt et al. (1996) or an imported GenX fit in the "
                "sidebar, where all parameters are."
            ),
            flex="1 1 100%",
        ),
        genx_card,
        card("Real space (drag to rotate, scroll to zoom)", render3d, flex="1 1 100%"),
        card("Off-specular map", off_plot, explain("bornagain"), explain("growth"), explain("cofe_pt"), explain("wsi"), flex="1 1 100%"),
        card("Specular reflectivity", spec_plot, flex="1 1 100%"),
        sizing_mode="stretch_width",
        margin=0,
        name="bornagain",
    )
    return body, controls


def make_app():
    w = _sliders()

    left_map = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    left_c = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    right_det = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    right_c = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    right_map = pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")
    table = pn.pane.HTML("", stylesheets=[TABLE_CSS], sizing_mode="stretch_width")

    def surface_params() -> SurfaceParams:
        return SurfaceParams(
            family=w["fam"].value,
            sigma=float(w["sigma"].value),
            xi=float(w["xi"].value),
            h=float(w["h"].value),
            N=int(w["N"].value),
            L=float(w["L"].value),
            seed=int(w["seed"].value),
            islands=bool(w["islands"].value),
            phi=float(w["phi"].value),
            delta=float(w["delta"].value),
            island_R=float(w["iR"].value),
            island_d=float(w["idd"].value),
        )

    def measure_params() -> MeasureParams:
        return MeasureParams(
            wavelength=float(w["wav"].value),
            alpha_deg=float(w["alpha"].value),
            scan=str(w["scan"].value),
            engine=str(w["engine"].value),
            qpar_max=float(w["qpar"].value),
            n_real=int(w["nreal"].value),
            sample_mm=float(w["sample"].value),
            n_pts=int(w["npts"].value),
            rock_range_deg=float(w["rock"].value),
            dq=float(w["dq"].value),
            xi_coh=float(w["xic"].value),
            footprint=bool(w["foot"].value),
            use_dwba=bool(w["dwba"].value),
            noise=float(w["noise"].value),
            pixel_dq=float(w["pix"].value),
            seed=int(w["seed"].value),
        )

    def refresh(_=None):
        t0 = time.perf_counter()
        sp = surface_params()
        mp = measure_params()
        surf = _surface_cached(sp.cache_key())
        det = simulate_measurement(surf, mp)
        sf = fit_surface(surf, mp)
        an = analyse(surf, np.array([]), np.array([]), det.qz_ref, fit=sf.params)
        identified = not sf.unidentified_xi_h

        x = surf.x
        left_map.object = _heatmap(surf.z, x, "True z(x,y) — illustrative")

        fig, ax = plt.subplots(1, 3, figsize=(8.8, 3.0))
        g = g_of_C(an.C_true, sp.sigma)
        ax[0].plot(an.R, an.C_true, "k", label="C(R) theory")
        ax[0].plot(an.R, an.C_emp, "C0--", label="C from map")
        ax[0].set_xlabel("R (Å)")
        ax[0].set_ylabel("C(R) (Å²)")
        ax[0].legend(fontsize=7)
        ax[1].plot(an.R, g, "k", label="g(R)=2σ²−2C")
        ax[1].set_xlabel("R (Å)")
        ax[1].set_ylabel("g(R) (Å²)")
        ax[1].legend(fontsize=7)
        ax[2].semilogy(an.q, an.P_true, "k", label="true PSD")
        ax[2].set_xlabel(r"$q_\parallel$ (Å$^{-1}$)")
        ax[2].set_ylabel("P (arb.)")
        ax[2].legend(fontsize=7)
        fig.suptitle("True C(R), g(R), PSD", fontsize=9)
        fig.tight_layout()
        left_c.object = fig

        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        if det.scan == "qmap":
            from matplotlib.colors import LogNorm

            vals = np.clip(det.intensity, 1e-9, None)
            im = ax.imshow(
                vals,
                origin="lower",
                aspect="auto",
                extent=[det.x[0], det.x[-1], det.y[0], det.y[-1]],
                cmap="magma",
                norm=LogNorm(vmin=float(vals.max()) * 1e-3, vmax=float(vals.max())),
            )
            ax.set_xlabel(det.xlabel)
            ax.set_ylabel(det.ylabel)
            ax.grid(False)
            fig.colorbar(im, ax=ax, fraction=0.046, label="arb.")
            if det.meta and mp.use_dwba:
                ax.axhline(det.meta["alpha_c_deg"], color="w", ls=":", lw=1)
                ax.text(det.x[-1], det.meta["alpha_c_deg"], "α_c ", color="w", fontsize=7,
                        ha="right", va="bottom")
        else:
            ax.plot(det.x, det.intensity, "k")
            ax.set_xlabel(det.xlabel)
            ax.set_ylabel(det.ylabel)
            ax.set_yscale("log")
            if det.scan == "inplane" and det.meta:
                ax.axvspan(0.0, det.meta["q_res"], color="#e4e4e7", alpha=0.6, lw=0)
                ax.text(det.meta["q_res"] * 0.5, 0.02, "unresolved", rotation=90, fontsize=6,
                        color="#71717a", transform=ax.get_xaxis_transform(), ha="center")
            if det.scan == "specular" and det.meta:
                ax.axvline(det.meta["q_c"], color="#d97706", ls=":", lw=1)
                ax.text(det.meta["q_c"], 0.04, " q_c", fontsize=7, color="#d97706",
                        transform=ax.get_xaxis_transform())
        ax.set_title(det.title, fontsize=9)
        fig.tight_layout()
        right_det.object = fig

        fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.2))
        ax[0].plot(an.R, an.C_true, "k", lw=2, label="true C")
        ax[0].plot(an.R, an.C_fit, "C3", label="fit C")
        if np.isfinite(an.C_inv).any():
            ax[0].plot(an.R, an.C_inv, "C0:", lw=1, label="Hankel invert")
        ax[0].set_xlabel("R (Å)")
        ax[0].set_ylabel("C(R) (Å²)")
        ax[0].legend(fontsize=7)
        ax[1].semilogy(an.q, an.P_true, "k", label="true PSD")
        ax[1].semilogy(an.q, an.P_fit, "C3--", label="fit PSD")
        ax[1].set_xlabel(r"$q_\parallel$ (Å$^{-1}$)")
        ax[1].set_ylabel("P (arb.)")
        ax[1].legend(fontsize=7)
        fig.suptitle("Fit vs true (shapes only)", fontsize=9)
        fig.tight_layout()
        right_c.object = fig

        if identified:
            right_map.object = _heatmap(
                an.z_rebuild,
                x,
                "NOT the original — random-phase rebuild from fitted C(R)",
                cmap="cividis",
            )
        else:
            fig, ax = plt.subplots(figsize=(4.6, 3.8))
            ax.axis("off")
            ax.text(0.5, 0.5, "ξ and h are unidentified\n(specular has no q∥)", ha="center",
                    va="center", fontsize=10, color="#71717a")
            right_map.object = fig

        def row(name, true, fit_pair):
            val, err = fit_pair
            val_s = "—" if not np.isfinite(val) else f"{val:.3g}"
            err_s = "—" if not np.isfinite(err) else f"{err:.2g}"
            return f"<tr><td>{name}</td><td>{true:.3g}</td><td>{val_s}</td><td>{err_s}</td></tr>"

        html = (
            "<table class='cs-table'>"
            "<tr><th>Parameter</th><th>True</th><th>Fit</th><th>1σ</th></tr>"
            + row("σ (Å)", sp.sigma, an.fit["sigma"])
            + row("ξ (Å)", sp.xi, an.fit["xi"])
            + row("h", sp.h, an.fit["h"])
            + "</table>"
        )
        html += f"<p class='cs-note'>{sf.note}</p>"
        if identified:
            html += f"<p class='cs-note'>{an.note}</p>"
        if sp.islands:
            html += (
                "<p class='cs-note'><b>Islands on:</b> heights are no longer Gaussian, so σ, ξ, h are "
                f"effective values. The map rms is {float(surf.z.std()):.3g} Å, not the σ slider.</p>"
            )
        table.object = html
        payload = params_to_json(sp, mp)
        w["json_box"].value = json.dumps(payload, indent=2)
        dt = time.perf_counter() - t0
        v = dwba_validity(mp.alpha_deg, float(surf.z.std()), sp.xi, mp.wavelength)
        warn = ""
        if v["kz_sigma"] > 0.5 or v["xi_kz2_over_k0"] > 0.1:
            warn = (
                f" · <span style='color:#b45309'><b>DWBA validity:</b> k_zσ={v['kz_sigma']:.2f}, "
                f"ξk_z²/k₀={v['xi_kz2_over_k0']:.2f}</span>"
            )
        w["status"].object = (
            f"<span class='cs-muted'>Updated in <b>{dt:.2f}s</b> · N={sp.N} · "
            f"scan={mp.scan} · {mp.engine} · illustrative{warn}</span>"
        )

    def reroll(_):
        w["seed"].value = int(w["seed"].value) + 1

    w["reroll"].on_click(reroll)

    debounce_handle = {"h": None}

    def schedule_refresh(*_a, **_k):
        if in_pyodide():
            refresh()
            return
        try:
            from tornado.ioloop import IOLoop

            loop = IOLoop.current()
        except Exception:
            refresh()
            return
        if debounce_handle["h"] is not None:
            try:
                loop.remove_timeout(debounce_handle["h"])
            except Exception:
                pass
        debounce_handle["h"] = loop.call_later(0.18, refresh)

    watched = [
        w["fam"],
        w["sigma"],
        w["xi"],
        w["h"],
        w["N"],
        w["L"],
        w["seed"],
        w["islands"],
        w["phi"],
        w["delta"],
        w["iR"],
        w["idd"],
        w["wav"],
        w["alpha"],
        w["scan"],
        w["engine"],
        w["qpar"],
        w["nreal"],
        w["sample"],
        w["npts"],
        w["rock"],
        w["dq"],
        w["xic"],
        w["foot"],
        w["dwba"],
        w["noise"],
        w["pix"],
    ]
    for widget in watched:
        widget.param.watch(lambda *a, **k: schedule_refresh(), "value")

    def copy_json(_):
        w["status"].object = (
            "<span class='cs-muted'>Params JSON is in the box below (session only).</span>"
        )

    w["export"].on_click(copy_json)

    refresh()

    # Diagnostic sweep: locked surface, Run only (not on slider ticks).
    sweep_cache: dict = {"report": None, "fig": None}
    hold_ideal = pn.widgets.Checkbox(
        name="Hold other knobs at ideal (noiseless, Δq=0, in-plane scan, no footprint)",
        value=True,
    )
    knee_w = pn.widgets.FloatSlider(
        name="knee |Δξ|/ξ", start=0.05, end=0.30, step=0.01, value=0.10
    )
    ngrid_w = pn.widgets.IntSlider(
        name="points per axis",
        start=6,
        end=12,
        step=1,
        value=6 if in_pyodide() else 8,
    )
    axes_w = pn.widgets.MultiChoice(
        name="axes to sweep",
        options=list(AXES),
        value=["qpar_max"],
        max_items=len(AXES),
    )
    run_sweep_btn = pn.widgets.Button(
        name="Run sweep", button_type="primary", width=160
    )
    sweep_status = pn.pane.Markdown(
        "Diagnostic sweep is cached until you click **Run sweep**. "
        "It does not recompute the two-column view. Illustrative.",
        sizing_mode="stretch_width",
        name="sweep-status",
    )
    sweep_summary = pn.pane.Markdown("", sizing_mode="stretch_width", name="sweep-limiter")
    sweep_plot = pn.pane.Matplotlib(
        dpi=90, tight=True, sizing_mode="stretch_width", name="sweep-plots"
    )
    qrange_note = pn.pane.Markdown(
        "qz_min / qz_max are **derived** (not a live control). "
        "`rock_range_deg` is the optional q-window sweep for rocking. "
        "N stays at the current grid (capped at 96 in WASM). "
        "Scores are |σ̂−σ|/σ, |ξ̂−ξ|/ξ, |ĥ−h| and RMS log C(R) — **not** z RMSE. "
        "Specular points flag ξ/h as unidentified; the auxiliary rocking kernel is a cheat.",
        sizing_mode="stretch_width",
    )

    def _run_sweep(_=None):
        t0 = time.perf_counter()
        sp = surface_params()
        if in_pyodide():
            sp = SurfaceParams(**{**sp.__dict__, "N": min(int(sp.N), 96)})
        surf = _surface_cached(sp.cache_key())
        mp = measure_params()
        axes = tuple(axes_w.value) or ("xi_coh",)
        n_jobs_est = max(1, int(ngrid_w.value)) * len(axes)
        sweep_status.object = (
            f"Running diagnostic sweep on locked surface "
            f"(N={sp.N}, ~{n_jobs_est} forward+fit calls)…"
        )
        last_push = {"i": -1}

        def progress(i, n, axis, val):
            if i == last_push["i"]:
                return
            last_push["i"] = i
            sweep_status.object = (
                f"Sweeping **{axis}** = `{val}` ({i}/{n}) — illustrative, not z RMSE"
            )

        try:
            report = run_diagnostic_sweep(
                surf,
                measure=mp,
                hold_ideal=bool(hold_ideal.value),
                knee_thresh=float(knee_w.value),
                n_grid=int(ngrid_w.value),
                axes=axes,
                progress=progress,
            )
        except Exception as exc:
            sweep_status.object = f"Sweep failed: {exc}"
            return
        fig = plot_report(report)
        sweep_cache["report"] = report
        sweep_cache["fig"] = fig
        sweep_plot.object = fig
        sweep_summary.object = f"**{report.summary}**"
        dt = time.perf_counter() - t0
        sweep_status.object = (
            f"Sweep cached ({dt:.1f}s, {len(axes)} axis/axes). "
            "Main view was not recomputed. Click Run sweep to refresh. Illustrative."
        )

    run_sweep_btn.on_click(_run_sweep)

    explain_panes: list = []

    def _explain(key: str):
        block = explain_block(key)
        explain_panes.append(block)
        return block

    def _with(widget, key: str):
        return with_explain(widget, key, sink=explain_panes)

    show_ex = pn.widgets.Switch(name="Show explanations", value=True, margin=(10, 10, 0, 10))
    show_ex_row = show_ex

    # Controls live in the sidebar; results are cards in the main area.
    surface_controls = section(
        "Surface (truth)",
        _with(w["fam"], "family"),
        _with(w["sigma"], "sigma"),
        _with(w["xi"], "xi"),
        _with(w["h"], "h"),
        _with(w["N"], "N"),
        _with(w["L"], "L"),
        _with(pn.Row(w["seed"], w["reroll"]), "seed"),
        _with(w["islands"], "islands"),
        _with(w["phi"], "phi"),
        _with(w["delta"], "delta"),
        _with(w["iR"], "island_R"),
        _with(w["idd"], "island_d"),
    )
    lab_controls = section(
        "Toy lab measurement",
        _with(w["wav"], "wavelength"),
        _with(w["alpha"], "alpha"),
        _with(w["scan"], "scan"),
        _with(w["engine"], "engine"),
        _with(w["npts"], "npts"),
        _with(w["qpar"], "qpar"),
        _with(w["nreal"], "nreal"),
        _with(w["dq"], "dq"),
        _with(w["foot"], "foot"),
        _with(w["sample"], "sample"),
        _with(w["rock"], "rock"),
        _with(w["xic"], "xic"),
        _with(w["dwba"], "dwba"),
        _with(w["noise"], "noise"),
        _with(w["pix"], "pix"),
    )
    results = pn.FlexBox(
        card(
            "True surface",
            left_map,
            _explain("heatmap"),
            description="The simulated height field z(x, y) the toy lab measures.",
        ),
        card(
            "Simulated detector",
            right_det,
            _explain("detector"),
            description="What the toy lab records for the current scan settings.",
        ),
        card(
            "C(R), g(R) and PSD",
            left_c,
            _explain("CR"),
            _explain("gR"),
            _explain("psd"),
            description="Correlation, height-difference and power-spectrum views of the true surface.",
            flex="1 1 100%",
        ),
        card(
            "Fit vs true",
            right_c,
            _explain("fit_curves"),
            description="Shapes only; recovered from the measured line.",
            flex="1 1 100%",
        ),
        card(
            "Rebuilt surface",
            right_map,
            _explain("rebuild"),
            description="A random-phase draw from the fitted C(R), not the original surface.",
        ),
        card(
            "Fitted parameters",
            table,
            _explain("fit_table"),
            description="Recovered σ, ξ and h against the values you set.",
        ),
        card(
            "Session parameters",
            w["export"],
            w["json_box"],
            _explain("json"),
            description="Everything needed to reproduce this view.",
        ),
        flex_wrap="wrap",
        gap="16px",
        sizing_mode="stretch_width",
        margin=0,
    )
    notation_inline = pn.pane.LaTeX(
        r"Notation: \(\sigma\) rms height, \(\xi\) cutoff, "
        r"\(h\) Hurst, \(C(R)=\langle z(R)z(0)\rangle\).",
        renderer="mathjax",
        sizing_mode="stretch_width",
        styles={"font-size": "14px"},
    )
    notation_display = pn.pane.LaTeX(
        r"$$S_{\mathrm{diff}}\propto"
        r"\frac{e^{-q_z^{2}\sigma^{2}}}{q_z^{2}}"
        r"\int_0^{\infty} R\,dR\,J_0(q_\parallel R)\bigl(e^{q_z^{2}C}-1\bigr)$$",
        renderer="mathjax",
        sizing_mode="stretch_width",
        styles={"font-size": "14px"},
    )
    explain_panes.extend([notation_inline, notation_display])
    notation_card = card(
        "Notation",
        notation_inline,
        notation_display,
        description="Symbols and the Born diffuse-scattering kernel used throughout.",
        flex="0 0 auto",
    )
    explain_panes.append(notation_card)

    def _set_explain_visible(*_a, **_k):
        vis = bool(show_ex.value)
        for pane in explain_panes:
            pane.visible = vis

    show_ex.param.watch(_set_explain_visible, "value")

    explain_panes.append(qrange_note)
    diag_body = pn.Column(
        _explain("sweep"),
        qrange_note,
        pn.Row(run_sweep_btn, hold_ideal),
        pn.Row(knee_w, ngrid_w),
        axes_w,
        sweep_status,
        sweep_summary,
        sweep_plot,
        sizing_mode="stretch_width",
        name="diagnostic-sweep",
    )

    one_d_body = _one_d_tab(_explain)
    ba_body, ba_controls = _bornagain_tab(_explain)

    wasm_note = ""
    if in_pyodide():
        wasm_note = (
            "<br>Running in <b>WebAssembly</b> in this browser. Grid size N is capped at 96 "
            "and updates are slower than the local Panel server (python -m app). "
            "A full diagnostic sweep is slow in WASM; run one axis (q∥ range) with 6 points."
        )
    banner = pn.pane.HTML(
        f"<div class='cs-alert'><div>{BANNER}{wasm_note}</div></div>",
        stylesheets=[BANNER_CSS],
        sizing_mode="stretch_width",
        margin=0,
    )
    footer = pn.pane.Markdown(
        FOOTER, stylesheets=[MARKDOWN_CSS], sizing_mode="stretch_width", margin=(8, 0, 0, 0)
    )
    badge = pn.pane.HTML(
        "<span class='cs-badge'>Illustrative · not measured data</span>",
        stylesheets=[BANNER_CSS],
        margin=(14, 0, 0, 0),
    )

    live_view = pn.Column(
        pn.Row(w["status"], sizing_mode="stretch_width", margin=0),
        notation_card,
        results,
        sizing_mode="stretch_width",
        margin=0,
    )
    lab_tabs = pn.Tabs(
        ("Live view", live_view),
        ("Diagnostic sweep", card("Diagnostic sweep", diag_body, flex="1 1 100%")),
        ("1D surface", one_d_body),
        ("BornAgain multilayer", ba_body),
        sizing_mode="stretch_width",
        dynamic=False,
    )
    top = [
        ("Explore", explore_tab()),
        ("Lab", pn.Column(banner, lab_tabs, sizing_mode="stretch_width", margin=0)),
    ]
    if measured.available():  # needs the git-ignored data folder; the static build bundles it
        top.append(("Measured", measured.measured_tab()))
    tabs = pn.Tabs(*top, sizing_mode="stretch_width", dynamic=False)
    explore_note = pn.pane.Markdown(
        "Each Explore stage keeps its controls beside its plots. "
        "The surface, lab and BornAgain controls live in the **Lab** tab.",
        sizing_mode="stretch_width",
        stylesheets=[MARKDOWN_CSS],
    )

    # Explore stages carry their own controls. In Lab, the BornAgain sub-tab
    # swaps its parameters into the sidebar in place of the surface and lab controls.
    ba_tab = len(lab_tabs) - 1
    lab_sidebar = [show_ex_row, surface_controls, lab_controls]

    def _swap_sidebar(*_a, **_k):
        on_lab = tabs.active == 1
        on_ba = on_lab and lab_tabs.active == ba_tab and ba_controls is not None
        explore_note.visible = not on_lab
        show_ex_row.visible = on_lab
        for sec in lab_sidebar[1:]:
            sec.visible = on_lab and not on_ba
        if ba_controls is not None:
            ba_controls.visible = on_ba

    tabs.param.watch(_swap_sidebar, "active")
    lab_tabs.param.watch(_swap_sidebar, "active")
    _swap_sidebar()

    template = pn.template.VanillaTemplate(
        title="X-ray scattering",
        design=Shadcn,
        header=[badge],
        sidebar=[explore_note, show_ex_row, surface_controls, lab_controls, *([ba_controls] if ba_controls else [])],
        main=[tabs, footer],
        sidebar_width=380,
    )
    return template


def serve(port: int = 5009, show: bool = False, **kwargs):
    app = make_app()
    pn.serve(
        app,
        port=port,
        show=show,
        title="X-ray scattering toy",
        address="0.0.0.0",
        inline=True,
        **kwargs,
    )


if __name__ == "__main__":
    serve()
