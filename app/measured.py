"""Measured tab: the XSACT wedge-corrected GISAXS maps of the Pd and CuMn films.

Picks a map (sample, beam size, omega), shows it on a log scale with the direct
beam, horizon, specular and Yoneda lines, and takes a Q_z cut (exit-angle scan
beside the rod) and a Q_xy cut (in-plane, through the Yoneda or specular band).
The calibration table gives the true incidence angle (from the specular) and the
critical angle (from the Yoneda) of every map.

Locally it needs fabio and the data folder (git-ignored). The static build
bundles the maps as compact .npz files (``app/build_static.py``), so the tab also
runs in the browser; checkouts without the data leave it out.
"""

from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
import panel as pn

try:
    from app.theme import MARKDOWN_CSS, TABLE_CSS, card
    from app.uikit import debounced, in_pyodide
except ImportError:  # panel serve app/main.py
    from theme import MARKDOWN_CSS, TABLE_CSS, card
    from uikit import debounced, in_pyodide

DATA = Path(__file__).resolve().parents[1] / "data" / "experimental" / "xsact_pd_cumn_2026-11"
XPERT = Path(__file__).resolve().parents[1] / "data" / "experimental" / "xpert_fepd_2026-11"
ROCKING_FILES = [("rocking_175_long_FePd_Diffuse.csv", "FePd"), ("Rocking_23.csv", "no sample ID"),
                 ("rocking_25_long_FePd_Diffuse.csv", "FePd")]
SERIES_STYLE = {("Pd", "large"): ("#2563eb", "o"), ("Pd", "small"): ("#60a5fa", "s"),
                ("CuMn", "large"): ("#dc2626", "o"), ("CuMn", "small"): ("#f87171", "s")}

SPEC_COLOR, YON_COLOR, HOR_COLOR, CUT_COLOR = "#f472b6", "#facc15", "#e2e8f0", "#22d3ee"
OMEGA_COLORS = ["#1d4ed8", "#0891b2", "#059669", "#65a30d", "#ca8a04", "#ea580c", "#dc2626"]


def _bundle() -> Path:
    """The Pyodide build's .npz maps + X'Pert CSVs (next to this file, or in the working folder)."""
    for base in (Path(__file__).resolve().parent / "data", Path("data")):
        if (base / "measured").is_dir():
            return base / "measured"
    return Path("data") / "measured"


BUNDLE = _bundle()
if in_pyodide():
    XPERT = BUNDLE


def available() -> bool:
    if in_pyodide():
        return BUNDLE.exists()
    if not DATA.exists():
        return False
    try:
        import fabio  # noqa: F401
    except ImportError:
        return False
    return True


@lru_cache(maxsize=32)
def _load(path: str):
    if path.endswith(".npz"):
        from xray_scattering.data.xsact import load_qmap_npz

        return load_qmap_npz(path)
    from xray_scattering.data.xsact import load_qmap

    return load_qmap(path)


@lru_cache(maxsize=1)
def _catalogue():
    """{(sample, beam): {omega: path}} and every map's calibration, computed once."""
    from xray_scattering.data.cuts import calibrate
    from xray_scattering.data.xsact import list_qmap_bundle, list_qmaps

    files: dict = defaultdict(dict)
    cals: dict = {}
    for r in (list_qmap_bundle(BUNDLE) if in_pyodide() else list_qmaps(DATA)):
        key = (r["sample"], r["beam"])
        files[key][r["omega_deg"]] = str(r["path"])
        cals[(key, r["omega_deg"])] = calibrate(_load(str(r["path"])))
    return dict(files), cals


def _md(text: str, **kw):
    return pn.pane.Markdown(text, stylesheets=[MARKDOWN_CSS], sizing_mode="stretch_width", **kw)


def _mpl():
    return pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")


def _calibration_table(cals):
    import pandas as pd

    from xray_scattering.data.cuts import TABULATED, critical_angle, theta_c_deg

    rows = []
    by_series = defaultdict(list)
    for ((sample, beam), om), c in sorted(cals.items()):
        by_series[(sample, beam)].append(c)
    for (sample, beam), cs in sorted(by_series.items()):
        ac, spread, n = critical_angle(cs)
        t = TABULATED.get(sample)
        tab = theta_c_deg(t["rho"], t["f"], t["M"], 1.54189) if t else np.nan
        off = np.median([c.alpha_i_deg - c.omega_deg for c in cs])
        rows.append({
            "sample": sample, "beam": beam,
            "α_i − ω (°)": f"{off:+.3f}",
            "α_c (°)": f"{ac:.3f} ± {spread:.3f} (n={n})",
            "α_c bulk (°)": f"{tab:.3f}",
            "ρ_e / bulk": f"{(ac / tab) ** 2:.2f}",
        })
    return pd.DataFrame(rows)


def _per_map_table(cals, sample, beam):
    import pandas as pd

    rows = []
    for ((s, b), om), c in sorted(cals.items()):
        if (s, b) != (sample, beam):
            continue
        rows.append({
            "ω (°)": f"{om:g}",
            "specular Q_z": f"{c.qz_specular:.4f}",
            "α_i (°)": f"{c.alpha_i_deg:.3f}",
            "Yoneda Q_z": f"{c.qz_yoneda:.4f}",
            "α_c (°)": f"{c.alpha_c_deg:.3f}" + ("" if c.alpha_i_deg > 1.05 * c.alpha_c_deg else " *"),
        })
    return pd.DataFrame(rows)


def _compare_card(files, cals):
    """X'Pert FePd scans beside the equivalent quantities taken from the GISAXS maps."""
    import matplotlib.pyplot as plt

    from xray_scattering.data.compare import (
        gisaxs_reflectivity, gisaxs_ridge_diffuse, map_for_qz, match_scale, rocking_to_q, xpert_reflectivity)
    from xray_scattering.data.cuts import qxy_cut
    from xray_scattering.data.xpert import read_xpert_csv

    spec = read_xpert_csv(XPERT / "Specular_FePd.csv")
    off = read_xpert_csv(XPERT / "Specular_Off_Spec_7Hr_FePd_Diffuse.csv")
    qz_x, R_x, _, off_x = xpert_reflectivity(spec, off)
    rockings = [(rocking_to_q(read_xpert_csv(XPERT / f)), who) for f, who in ROCKING_FILES if (XPERT / f).exists()]

    keys = [k for k in SERIES_STYLE if k in files]
    pick = pn.widgets.CheckButtonGroup(
        name="GISAXS series", options={f"{s} {b}": f"{s}|{b}" for s, b in keys},
        value=[f"{s}|{b}" for s, b in keys if b == "large"])
    match = pn.widgets.Checkbox(name="scale the GISAXS ridge diffuse onto the X'Pert offset scan", value=True)
    rock_sample = pn.widgets.RadioButtonGroup(name="GISAXS sample for the lateral cut", options=["Pd", "CuMn"],
                                              value="Pd")
    rock_beam = pn.widgets.RadioButtonGroup(name="beam", options=["large", "small"], value="large")
    refl_plot, ridge_plot, lat_plot = _mpl(), _mpl(), _mpl()

    def maps_of(sample, beam):
        key = (sample, beam)
        return [(_load(files[key][om]), cals[(key, om)]) for om in sorted(files.get(key, {}))]

    def refresh():
        chosen = [tuple(v.split("|")) for v in pick.value]

        # reflectivity
        fig, ax = plt.subplots(figsize=(5.2, 3.8))
        ok = R_x > 0
        ax.semilogy(qz_x[ok], R_x[ok], color="#0f172a", lw=1.2, label="X'Pert FePd: true specular")
        for key in chosen:
            col, mk = SERIES_STYLE[key]
            pts = np.array([gisaxs_reflectivity(q, c) for q, c in maps_of(*key)])
            lab = f"GISAXS {key[0]} {key[1]}: specular / direct" + (" (direct beam shadowed)" if key[1] == "small" else "")
            ax.semilogy(pts[:, 0], pts[:, 1], mk, color=col, ms=5, label=lab,
                        mfc="none" if key[1] == "small" else col)
        ax.axhline(1, color="#94a3b8", lw=0.6, ls=":")
        ax.set_xlim(0, 0.2)
        ax.set_ylim(1e-6, 5)
        ax.set_xlabel("Q_z (Å⁻¹)")
        ax.set_ylabel("R")
        ax.set_title("Specular reflectivity", fontsize=9)
        ax.legend(fontsize=6.5)
        fig.tight_layout()
        refl_plot.object = fig
        plt.close(fig)

        # diffuse along the specular ridge (alpha_i = alpha_f)
        fig, ax = plt.subplots(figsize=(5.2, 3.8))
        ax.semilogy(qz_x, off_x, color="#0f172a", lw=1.2, label="X'Pert FePd: offset scan (ω − 0.1°)")
        for key in chosen:
            col, mk = SERIES_STYLE[key]
            pts = np.array([gisaxs_ridge_diffuse(q, c) for q, c in maps_of(*key)])
            f = match_scale(qz_x, off_x, pts[:, 0], pts[:, 1]) if match.value else 1.0
            ax.semilogy(pts[:, 0], pts[:, 1] * f, mk + "-", color=col, ms=5, lw=0.8,
                        mfc="none" if key[1] == "small" else col,
                        label=f"GISAXS {key[0]} {key[1]}" + (f" ×{f:.3g}" if match.value else ""))
        ax.set_xlim(0, 0.36)
        ax.set_xlabel("Q_z (Å⁻¹)")
        ax.set_ylabel("relative to the specular plateau")
        ax.set_title("Diffuse beside the specular ridge (α_f = α_i)", fontsize=9)
        ax.legend(fontsize=6.5)
        fig.tight_layout()
        ridge_plot.object = fig
        plt.close(fig)

        # lateral: rocking curves vs GISAXS Q_xy cuts at the same Q_z
        fig, ax = plt.subplots(figsize=(9.5, 4.2))
        maps = maps_of(rock_sample.value, rock_beam.value)
        cols = ["#2563eb", "#ea580c", "#16a34a"]
        for (r, who), col in zip(rockings, cols):
            core = np.abs(r.qx) > 3e-5  # drop the specular peak itself
            top = np.nanmax(r.rate[core])
            neg, pos = core & (r.qx < 0), core & (r.qx > 0)
            ax.loglog(-r.qx[neg], r.rate[neg] / top, ".", ms=2.5, color=col,
                      label=f"X'Pert 2θ = {r.two_theta:g}° ({who}), q_x < 0")
            ax.loglog(r.qx[pos], r.rate[pos] / top, "+", ms=3, color=col, alpha=0.6, label="… q_x > 0")
            sel = map_for_qz(maps, r.qz_mean)
            if sel is None:
                ax.plot([], [], " ", label=f"  no GISAXS map reaches Q_z = {r.qz_mean:.3f}")
                continue
            q, c = sel
            cut = qxy_cut(q, r.qz_mean - 0.0015, r.qz_mean + 0.0015)
            ok = np.isfinite(cut.I) & (cut.I > 0) & (cut.x > 0)
            ax.loglog(cut.x[ok], cut.I[ok] / np.nanmax(cut.I[ok]), "-", color=col, lw=1,
                      label=f"GISAXS {q.label}, Q_z = {r.qz_mean:.3f}")
        ax.set_xlabel("|q_∥| (Å⁻¹): q_x (X'Pert), Q_xy (GISAXS)")
        ax.set_ylabel("each curve / its own max")
        ax.set_title("Lateral: rocking curves and GISAXS in-plane cuts at the same Q_z", fontsize=9)
        ax.legend(fontsize=6.5, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False)
        fig.tight_layout()
        lat_plot.object = fig
        plt.close(fig)

    run = debounced(refresh)
    for wdg in (pick, match, rock_sample, rock_beam):
        wdg.param.watch(lambda *a, **k: run(), "value")
    refresh()

    text = _md(
        "The X'Pert scans are of **FePd_Diffuse** (Rocking_23 has no sample ID); the maps are of the "
        "**Pd** and **CuMn** films, so these put the instruments side by side, not one sample twice.  \n"
        "**Reflectivity:** each map holds its specular spot and the direct beam behind the same beamstop "
        "strip; their ratio estimates R at the map's calibrated α_i. Low angles fall short of 1 where the "
        "beam overfills the sample (no footprint correction). In the small-beam maps the sample shadows "
        "the direct beam, so R comes out above 1 (open markers).  \n"
        "**Ridge diffuse:** the X'Pert offset scan keeps α_f ≈ α_i; on a map that is the diffuse just beside "
        "the specular spot (Q_xy 0.006–0.012 Å⁻¹, out of plane). One point per map; compare shapes.  \n"
        "**Lateral:** a rocking curve's q_x only reaches ~k(2θ)²/2, a few 10⁻³ Å⁻¹ (0.2–2 µm), and ends in "
        "its Yoneda wings; the GISAXS cut at the same Q_z starts at the beamstop (~3×10⁻³ Å⁻¹) and runs to "
        "0.12 Å⁻¹. Together they span the roughness spectrum over ~3 decades. The X'Pert detector is open "
        "out of plane, so its curve is a 1D projection of the 2D spectrum (power laws one less steep). "
        "2θ = 2.5° sits at Q_z = 0.178, above the top of the maps."
    )
    controls = pn.Row(pick, match, sizing_mode="stretch_width", styles={"flex-wrap": "wrap"})
    lat_controls = pn.Row(rock_sample, rock_beam, sizing_mode="stretch_width", styles={"flex-wrap": "wrap"})
    top = pn.Row(
        pn.Column(refl_plot, styles={"flex": "1 1 360px", "min-width": "0"}),
        pn.Column(ridge_plot, styles={"flex": "1 1 360px", "min-width": "0"}),
        sizing_mode="stretch_width",
        styles={"flex-wrap": "wrap"},
    )
    return card("Compared with the X'Pert scans", text, controls, top, lat_controls, lat_plot, flex="1 1 100%")


def measured_tab():
    import matplotlib.pyplot as plt
    import pandas as pd
    from matplotlib.colors import LogNorm

    from xray_scattering.data.cuts import qxy_cut, qz_cut

    files, cals = _catalogue()
    samples = sorted({s for s, _ in files})
    sample = pn.widgets.RadioButtonGroup(name="Sample", options=samples, value=samples[-1])
    beam = pn.widgets.RadioButtonGroup(name="Beam", options=["large", "small"], value="large")
    omega = pn.widgets.Select(name="ω (nominal, °)", options=[], width=120)
    norm = pn.widgets.RadioButtonGroup(
        name="Normalise", options={"per second": "per_s", "per second per TransmittedFlux": "per_flux"},
        value="per_s")
    decades = pn.widgets.IntSlider(name="Colour range (decades)", start=2, end=7, value=5)
    angles = pn.widgets.RadioButtonGroup(
        name="Lines at", options={"calibrated α_i": "cal", "nominal ω": "nom"}, value="cal")
    zband = pn.widgets.RangeSlider(name="Q_z cut: Q_xy band (Å⁻¹)", start=-0.01, end=0.12,
                                   value=(0.006, 0.012), step=0.0005, format="0.0000")
    xcut_at = pn.widgets.RadioButtonGroup(name="Q_xy cut through",
                                          options=["Yoneda", "specular", "custom"], value="Yoneda")
    xcut_qz = pn.widgets.FloatSlider(name="custom Q_z (Å⁻¹)", start=0.0, end=0.17, step=0.001, value=0.06)
    xcut_hw = pn.widgets.FloatSlider(name="Q_xy cut half-width in Q_z (Å⁻¹)", start=0.0003, end=0.006,
                                     step=0.0001, value=0.0015, format="0.0000")
    compare = pn.widgets.RadioButtonGroup(
        name="Overlay on the cuts", options=["this map", "all ω", "both beams"], value="this map")
    widgets = [sample, beam, omega, norm, decades, angles, zband, xcut_at, xcut_qz, xcut_hw, compare]

    map_plot, zcut_plot, xcut_plot = _mpl(), _mpl(), _mpl()
    status = _md("")
    per_map = pn.widgets.Tabulator(pd.DataFrame(), show_index=False, disabled=True, sizing_mode="stretch_width",
                                   stylesheets=[TABLE_CSS], layout="fit_data_stretch")
    summary = pn.widgets.Tabulator(_calibration_table(cals), show_index=False, disabled=True,
                                   sizing_mode="stretch_width", stylesheets=[TABLE_CSS],
                                   layout="fit_data_stretch")

    def sync_omegas(*_):
        opts = sorted(files.get((sample.value, beam.value), {}))
        keep = omega.value if omega.value in opts else (0.3 if 0.3 in opts else opts[0])
        omega.options = opts
        omega.value = keep
        per_map.value = _per_map_table(cals, sample.value, beam.value)

    def lines_for(q, cal):
        a = np.radians(cal.alpha_i_deg if angles.value == "cal" else q.omega_deg)
        k = q.k
        ac = np.radians(cal.alpha_c_deg)
        return {
            "horizon": k * np.sin(a),
            "specular": 2 * k * np.sin(a),
            "Yoneda": k * (np.sin(a) + np.sin(ac)),
        }

    def xcut_band(q, cal):
        L = lines_for(q, cal)
        c = {"Yoneda": L["Yoneda"], "specular": L["specular"], "custom": float(xcut_qz.value)}[xcut_at.value]
        return c - xcut_hw.value, c + xcut_hw.value

    def series(q):
        """Maps to draw on the cuts: (label, QMap, calibration, colour)."""
        key = (sample.value, beam.value)
        if compare.value == "all ω":
            out = []
            for i, om in enumerate(sorted(files[key])):
                out.append((f"ω {om:g}°", _load(files[key][om]), cals[(key, om)],
                            OMEGA_COLORS[i % len(OMEGA_COLORS)]))
            return out
        if compare.value == "both beams":
            out = []
            for b, col in (("large", "#2563eb"), ("small", "#ea580c")):
                p = files.get((sample.value, b), {}).get(omega.value)
                if p:
                    out.append((f"{b} beam", _load(p), cals[((sample.value, b), omega.value)], col))
            return out
        return [("this map", q, cals[(key, omega.value)], "#2563eb")]

    def refresh():
        key = (sample.value, beam.value)
        if omega.value not in files.get(key, {}):
            return
        q = _load(files[key][omega.value])
        cal = cals[(key, omega.value)]
        I = q.normalised(norm.value)
        unit = "counts/s" if norm.value == "per_s" else "counts/s per flux"

        # --- map
        fig, ax = plt.subplots(figsize=(5.6, 6.0))
        vmax = np.nanpercentile(I, 99.99)
        vmin = vmax / 10 ** decades.value
        shown = np.where(np.isfinite(I), np.clip(I, vmin, None), np.nan)  # zero counts at the floor, NaN = empty
        cmap = plt.get_cmap("magma").copy()
        cmap.set_bad("white")
        im = ax.imshow(shown, extent=q.extent, origin="upper", aspect="auto", cmap=cmap,
                       norm=LogNorm(vmin=vmin, vmax=vmax), interpolation="nearest")
        L = lines_for(q, cal)
        for name, col in (("horizon", HOR_COLOR), ("specular", SPEC_COLOR), ("Yoneda", YON_COLOR)):
            ax.axhline(L[name], color=col, lw=0.8, ls="--", label=name)
        ax.axvspan(*zband.value, color=CUT_COLOR, alpha=0.15, lw=0)
        lo, hi = xcut_band(q, cal)
        ax.axhspan(lo, hi, color=CUT_COLOR, alpha=0.25, lw=0)
        ax.set_xlabel("sign(Q_x)·|Q_xy| (Å⁻¹)")
        ax.set_ylabel("Q_z (Å⁻¹)")
        ax.set_title(q.label, fontsize=10)
        ax.grid(False)
        ax.legend(loc="upper right", fontsize=7, framealpha=0.6)
        fig.colorbar(im, ax=ax, fraction=0.046, label=unit)
        fig.tight_layout()
        map_plot.object = fig
        plt.close(fig)

        # --- Q_z cut (exit-angle scan beside the rod)
        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        for lab, qq, cc, col in series(q):
            c = qz_cut(qq, *zband.value, I=qq.normalised(norm.value))
            ok = np.isfinite(c.I) & (c.I > 0)
            ax.semilogy(c.x[ok], c.I[ok], lw=1, color=col, label=lab)
        for name, col in (("specular", SPEC_COLOR), ("Yoneda", YON_COLOR)):
            ax.axvline(L[name], color=col, lw=1, ls="--")
        ax.set_xlabel("Q_z (Å⁻¹)")
        ax.set_ylabel(unit)
        ax.set_title(f"Q_z cut, Q_xy ∈ [{zband.value[0]:.4f}, {zband.value[1]:.4f}]", fontsize=9)
        ax.legend(fontsize=7)
        fig.tight_layout()
        zcut_plot.object = fig
        plt.close(fig)

        # --- Q_xy cut (in-plane)
        fig, ax = plt.subplots(figsize=(5.2, 3.6))
        for lab, qq, cc, col in series(q):
            lo_, hi_ = xcut_band(qq, cc)
            c = qxy_cut(qq, lo_, hi_, I=qq.normalised(norm.value))
            ok = np.isfinite(c.I) & (c.I > 0) & (c.x > 0)
            ax.loglog(c.x[ok], c.I[ok], lw=1, color=col, label=f"{lab} (Q_z {0.5 * (lo_ + hi_):.4f})")
        ax.set_xlabel("Q_xy (Å⁻¹), positive side")
        ax.set_ylabel(unit)
        ax.set_title(f"Q_xy cut through the {xcut_at.value}" + ("" if xcut_at.value == "custom" else " line"),
                     fontsize=9)
        ax.legend(fontsize=7)
        fig.tight_layout()
        xcut_plot.object = fig
        plt.close(fig)

        status.object = (
            f"**{q.path.name}** · exposure {q.exposure_s:g} s · TransmittedFlux {q.flux:,.0f} · "
            f"nominal ω {q.omega_deg:g}°, from the specular α_i = **{cal.alpha_i_deg:.3f}°** "
            f"(Δ {cal.alpha_i_deg - q.omega_deg:+.3f}°) · Yoneda → α_c = {cal.alpha_c_deg:.3f}°"
        )
        xcut_qz.disabled = xcut_at.value != "custom"

    run = debounced(refresh)
    for wdg in widgets:
        wdg.param.watch(lambda *a, **k: run(), "value")
    sample.param.watch(sync_omegas, "value")
    beam.param.watch(sync_omegas, "value")
    sync_omegas()
    refresh()

    intro = _md(
        "Wedge-corrected GISAXS maps from the lab's Xeuss (Pilatus, Cu Kα, 2.497 m), reduced to "
        "(signed Q_xy, Q_z) by XSACT. **Measured data**, unlike the rest of the app. "
        "White areas are bins no pixel reached (beamstop, wedge, gaps). "
        "Lines use the incidence angle measured from each map's specular unless you pick nominal ω. "
        "Intensities are per second: TransmittedFlux changes with ω and sample in grazing incidence, "
        "so dividing by it does not bring the two beam sizes together. "
        "Notes: `docs/context/2026-11_xsact_pd_cumn.md`."
    )
    controls = pn.Column(
        pn.Row(sample, beam, omega, sizing_mode="stretch_width", styles={"flex-wrap": "wrap"}),
        pn.Row(norm, angles, compare, sizing_mode="stretch_width", styles={"flex-wrap": "wrap"}),
        pn.Row(decades, zband, sizing_mode="stretch_width", styles={"flex-wrap": "wrap"}),
        pn.Row(xcut_at, xcut_qz, xcut_hw, sizing_mode="stretch_width", styles={"flex-wrap": "wrap"}),
        sizing_mode="stretch_width",
    )
    plots = pn.Row(
        pn.Column(map_plot, styles={"flex": "3 1 420px", "min-width": "0"}),
        pn.Column(zcut_plot, xcut_plot, styles={"flex": "2 1 360px", "min-width": "0"}),
        sizing_mode="stretch_width",
        styles={"flex-wrap": "wrap"},
    )
    tables = pn.Row(
        pn.Column(_md("**This series, map by map** (\\* α_i ≤ 1.05 α_c: Yoneda not used)"), per_map,
                  styles={"flex": "1 1 380px", "min-width": "0"}),
        pn.Column(_md("**Per sample and beam** (α_c is the median over maps with α_i > 1.05 α_c; "
                      "bulk CuMn assumes ~10 % Mn)"), summary,
                  styles={"flex": "1 1 380px", "min-width": "0"}),
        sizing_mode="stretch_width",
        styles={"flex-wrap": "wrap"},
    )
    return pn.Column(
        card("Pd and CuMn films: GISAXS maps (Nov 2026)", intro, flex="1 1 100%"),
        card("Map and cuts", controls, status, plots, flex="1 1 100%"),
        card("Calibration", tables, flex="1 1 100%"),
        *([_compare_card(files, cals)] if (XPERT / "Specular_FePd.csv").exists() else []),
        sizing_mode="stretch_width",
        margin=0,
    )
