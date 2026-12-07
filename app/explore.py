"""Explore tab: from the growth equation to the power laws in Salditt et al. (1996).

Stages add one idea at a time. Each stage is a live numpy sim with its controls
inline; a ledger beside the stages collects the exponents measured so far,
next to theory and the paper's values. Stages build lazily on first visit.
"""

from __future__ import annotations

import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import panel as pn

try:
    from app.explore_text import STAGES
    from app.theme import CARD_CSS, MARKDOWN_CSS, TABLE_CSS, card
    from app.uikit import debounced, in_pyodide
except ImportError:  # flat layout (panel serve app/main.py, Pyodide)
    from explore_text import STAGES
    from theme import CARD_CSS, MARKDOWN_CSS, TABLE_CSS, card
    from uikit import debounced, in_pyodide

from xray_scattering.sim import detector as det
from xray_scattering.sim import growth as gr
from xray_scattering.sim import multilayer2d as ml
from xray_scattering.sim import wsi_salditt as ws
from xray_scattering.sim.bornagain_fesi import angles_to_q
from xray_scattering.sim.wsi_salditt import OPTICS
from xray_scattering.sim.powerlaws import BETA, PAPER_GAMMA_POINTS, fit_slope

SI_COLOR = "#93c5fd"
W_COLOR = "#52525b"


def _mpl():
    return pn.pane.Matplotlib(dpi=100, tight=True, sizing_mode="stretch_width")


def _md(text: str, **kw):
    return pn.pane.Markdown(text, stylesheets=[MARKDOWN_CSS], sizing_mode="stretch_width", **kw)


def _tex(text: str):
    return pn.pane.LaTeX(text, renderer="mathjax", sizing_mode="stretch_width")


def _guide(ax, x, slope, anchor_x, anchor_y, label, **kw):
    """Draw y = A x^slope through (anchor_x, anchor_y)."""
    x = np.asarray(x, dtype=float)
    ax.loglog(x, anchor_y * (x / anchor_x) ** slope, ls="--", lw=1, label=label, **kw)


# --- ledger ---------------------------------------------------------------------


class Ledger:
    """Exponents measured in the stages, beside theory and the paper."""

    ROWS = [
        # key, quantity, theory, paper
        ("beta", "Growth: w ∝ t<sup>β</sup>", "½ RD · ¼ EW · ⅜ Mullins · ⅓ KPZ", "—"),
        ("psd", "Spectrum: P ∝ q<sup>−n</sup>", "n = 2 EW · 4 Mullins", "P = 1/(2νq²), Eq. 3"),
        ("z_growth", "Lateral ξ ∝ t<sup>1/z</sup>", "z = 2 EW · 4 Mullins", "z = 2 (A, D, E)"),
        ("fresnel", "Specular: R ∝ q<sub>z</sub><sup>−n</sup>", "n = 4 (× e<sup>−q<sub>z</sub>²σ²</sup>)", "Fig. 1: q<sub>z</sub>⁻⁴ decay with roughness"),
        ("diff_line", "Diffuse: I ∝ q<sub>x</sub><sup>−n</sup> (line)", "n = 2: copies P(q) of EW in 1D", "—"),
        ("z_fwhm", "Bragg-sheet FWHM ∝ q<sup>z</sup>", "z = 2 EW", "Fig. 6: 2 ± 0.2 (A, D, E) · 1.37 (C)"),
        ("zone", "Zone integral ∝ q<sup>−n</sup> (lines)", "follows mean self-spectrum", "γ = 1.56–2.1 (2D, see stage 6)"),
        ("gamma", "Diffuse S(q<sub>∥</sub>) ∝ q<sub>∥</sub><sup>−γ</sup> (2D)", "2 − q<sub>z</sub>²B (log) · 2 + 2H (self-affine)", "1.59 A · 1.8 B · ≈1 D · 2.1 E · H = 0.7 C"),
        ("long", "Longitudinal diffuse ∝ q<sub>z</sub><sup>−n</sup>", "n ≈ 1 + γ: 3 (log) · 4.4 (H = 0.7)", "Fig. 2: 2.5–3 (A) · 4–4.5 (C)"),
        ("z_rep", "Vertical ξ<sub>⊥</sub> ∝ q<sup>−z</sup>", "z = 2 EW · 3/2 KPZ (1D)", "2 ± 0.2 (A, D, E) · 1.37 (C)"),
    ]

    def __init__(self):
        self.values: dict[str, str] = {}
        self.pane = pn.pane.HTML(sizing_mode="stretch_width", stylesheets=[TABLE_CSS])
        self.render()

    def set(self, key: str, text: str):
        self.values[key] = text
        self.render()

    def render(self):
        rows = "".join(
            f"<tr><td>{q}</td><td><b>{self.values.get(k, '—')}</b></td><td>{th}</td><td>{pa}</td></tr>"
            for k, q, th, pa in self.ROWS
        )
        self.pane.object = (
            "<table class='cs-table'><thead><tr><th>Power law</th><th>This sim</th>"
            f"<th>Theory</th><th>Salditt 1996</th></tr></thead><tbody>{rows}</tbody></table>"
        )


# --- stage 1: growth -------------------------------------------------------------


def _stage_grow(ledger: Ledger):
    model = pn.widgets.Select(name="Growth model", options=list(gr.MODELS), value="Edwards-Wilkinson")
    nu = pn.widgets.FloatSlider(name="ν, relaxation (Å)", start=0.5, end=40.0, step=0.5, value=8.4)
    kappa = pn.widgets.FloatSlider(name="κ, surface diffusion (Å³)", start=10.0, end=2000.0, step=10.0, value=300.0)
    lam = pn.widgets.FloatSlider(name="λ, KPZ nonlinearity", start=0.5, end=4.0, step=0.25, value=2.0)
    D = pn.widgets.FloatSlider(name="D, noise (Å²)", start=0.5, end=20.0, step=0.5, value=4.0)
    T = pn.widgets.DiscreteSlider(
        name="Film thickness (Å)", options=[300, 1000, 3000, 10000, 30000], value=10000
    )
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000, width=90)
    widgets = [model, nu, kappa, lam, D, T, seed]

    film_plot, w_plot = _mpl(), _mpl()
    status = _md("")

    def sync_visibility():
        m = model.value
        nu.visible = m in ("Edwards-Wilkinson", "KPZ")
        kappa.visible = m == "Mullins"
        lam.visible = m == "KPZ"

    def refresh():
        t0 = time.perf_counter()
        sync_visibility()
        m = model.value
        kpz = m == "KPZ"
        t_end = float(min(T.value, 3000 if kpz else T.value))
        p = gr.GrowthParams(
            model=m,
            nu=float(nu.value),
            kappa=float(kappa.value) if m == "Mullins" else 0.0,
            lam=float(lam.value) if kpz else 0.0,
            D=float(D.value), N=512, dx=4.0, seed=int(seed.value),
            n_real=2 if kpz else 8,
        )
        n_snap = 12
        t_log = gr.log_times(t_end, 36, 0.5)
        t_snap = np.linspace(t_end / n_snap, t_end, n_snap)
        times = np.unique(np.concatenate([t_log, t_snap]))
        run = gr.grow(p, times)
        w = run.width()

        # film cross-section: snapshots, offset for clarity, layers shaded
        idx = [int(np.argmin(np.abs(times - t))) for t in t_snap]
        h = run.h[idx, 0]  # first realisation
        spacing = 3.0 * max(float(w[idx[-1]]), 1e-6)
        fig, ax = plt.subplots(figsize=(6.2, 3.6))
        x = run.x
        prev = np.full_like(x, -spacing)
        cmap = plt.get_cmap("viridis")
        for k, hk in enumerate(h):
            z = hk - hk.mean() + k * spacing
            ax.fill_between(x, prev, z, color=SI_COLOR if k % 2 == 0 else W_COLOR, alpha=0.35, lw=0)
            ax.plot(x, z, color=cmap(k / (n_snap - 1)), lw=0.9)
            prev = z
        ax.set_xlim(x[0], x[-1])
        ax.set_xlabel("x (Å)")
        ax.set_ylabel("h + offset (Å)")
        ax.set_yticks([])
        ax.set_title(f"Surface every {t_end / n_snap:.0f} Å of growth (bottom: early)", fontsize=9)
        ax.grid(False)
        fig.tight_layout()
        film_plot.object = fig
        plt.close(fig)

        # width vs time
        wq = p.omega(gr.qgrid(p.N, p.dx))
        w_hi = float(wq.max())
        q_lo = 2 * np.pi / (p.N * p.dx)
        w_lo = float(p.omega(np.array([q_lo]))[0])
        t_lo = 10.0 / w_hi if w_hi > 0 else 1.0  # past the early RD-like crossover
        t_hi = 0.1 / w_lo if w_lo > 0 else t_end
        t_hi = min(t_hi, t_end)
        if kpz:  # KPZ saturates later than the linear estimate (z = 3/2)
            t_lo, t_hi = max(t_lo, 30.0), t_end
        on_log = np.isin(times, t_log)  # even weighting in log t
        beta, A = fit_slope(times[on_log], w[on_log], t_lo, t_hi)

        fig, ax = plt.subplots(figsize=(4.6, 3.6))
        ax.loglog(times, w, "o", ms=3, color="#18181b", label="w(t), sim")
        if np.isfinite(beta):
            tt = times[(times >= t_lo) & (times <= t_hi)]
            ax.loglog(tt, A * tt**beta, color="#dc2626", lw=2, label=f"fit β = {beta:.2f}")
        th = BETA[m]
        _guide(ax, times, th, times[len(times) // 2], w[len(times) // 2] * 1.6,
               f"t^{th:.3g} ({_short(m)})", color="#2563eb")
        if w_lo > 0:
            ax.axvline(1 / w_lo, color="#a1a1aa", lw=1, ls=":")
            ax.text(1 / w_lo, ax.get_ylim()[0] * 1.2, " saturation", fontsize=7, color="#71717a")
        ax.set_xlabel("t, film thickness (Å)")
        ax.set_ylabel("w, rms roughness (Å)")
        ax.legend(fontsize=7, loc="upper left")
        fig.tight_layout()
        w_plot.object = fig
        plt.close(fig)

        if np.isfinite(beta):
            ledger.set("beta", f"{beta:.2f} ({_short(m)})")
        status.object = (
            f"σ after {t_end:.0f} Å: **{w[-1]:.1f} Å** · {p.n_real} realisations · "
            f"{time.perf_counter() - t0:.2f} s"
        )

    def model_defaults(event):
        # KPZ only shows its exponent when the nonlinearity beats relaxation
        if event.new == "KPZ":
            nu.value, lam.value = 2.0, 3.0
        elif event.old == "KPZ":
            nu.value = 8.4

    model.param.watch(model_defaults, "value")
    _wire(widgets, refresh)
    sync_visibility()
    refresh()
    controls = pn.Row(
        pn.Column(model, T, seed, width=240),
        pn.Column(nu, kappa, lam, D, width=280),
        sizing_mode="stretch_width",
    )
    plots = pn.Row(
        pn.Column(film_plot, styles={"flex": "3 1 380px", "min-width": "0"}),
        pn.Column(w_plot, styles={"flex": "2 1 300px", "min-width": "0"}),
        sizing_mode="stretch_width",
        styles={"flex-wrap": "wrap"},
    )
    return controls, status, plots


# --- stage 2: spectrum -----------------------------------------------------------


def _stage_spectrum(ledger: Ledger):
    linear = [m for m in gr.MODELS if m != "KPZ"]
    model = pn.widgets.Select(name="Growth model", options=linear, value="Edwards-Wilkinson")
    nu = pn.widgets.FloatSlider(name="ν, relaxation (Å)", start=0.5, end=40.0, step=0.5, value=8.4)
    kappa = pn.widgets.FloatSlider(name="κ, surface diffusion (Å³)", start=10.0, end=2000.0, step=10.0, value=300.0)
    D = pn.widgets.FloatSlider(name="D, noise (Å²)", start=0.5, end=20.0, step=0.5, value=4.0)
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000, width=90)
    widgets = [model, nu, kappa, D, seed]
    psd_plot, xi_plot = _mpl(), _mpl()
    status = _md("")
    t_show = [30.0, 300.0, 3000.0, 30000.0]
    colors = ["#a1a1aa", "#2563eb", "#16a34a", "#dc2626"]

    def refresh():
        t0 = time.perf_counter()
        m = model.value
        nu.visible = m == "Edwards-Wilkinson"
        kappa.visible = m == "Mullins"
        p = gr.GrowthParams(
            model=m,
            nu=float(nu.value),
            kappa=float(kappa.value) if m == "Mullins" else 0.0,
            D=float(D.value), N=2048, dx=4.0, seed=int(seed.value), n_real=6,
        )
        ts = np.unique(np.concatenate([np.geomspace(10, 1e5, 15), t_show]))
        run = gr.grow(p, ts)

        fig, ax = plt.subplots(figsize=(5.4, 3.8))
        slope = float("nan")
        for t, c in zip(t_show, colors):
            k = int(np.argmin(np.abs(ts - t)))
            q, P = run.psd(k)
            qb, Pb = gr.log_bin(q, P, 45)
            ax.loglog(qb, Pb, "o", ms=3, color=c)
            ax.loglog(q, gr.ew_spectrum(q, t, p.omega, p.D), color=c, lw=1.2, label=f"t = {t:g} Å")
        q, P = run.psd(len(ts) - 1)
        if m != "random deposition":
            # steady range: modes with 2 omega t > 3 at the last time
            w = p.omega(q)
            slope, _ = fit_slope(q, P, xmin=float(q[np.argmax(2 * w * ts[-1] > 3)]), xmax=0.5)
        ax.set_xlabel("q (Å⁻¹)")
        ax.set_ylabel("P(q) (Å³)")
        ax.set_title("Dots: simulation · lines: mode-by-mode formula", fontsize=9)
        ax.legend(fontsize=7, loc="lower left")
        fig.tight_layout()
        psd_plot.object = fig
        plt.close(fig)

        xis = np.array([gr.correlation_length(run.h[k], p.dx) for k in range(len(ts))])
        L = p.N * p.dx
        ok = np.isfinite(xis) & (xis > 3 * p.dx) & (xis < 0.1 * L) & (ts >= 30)
        inv_z, A = fit_slope(ts[ok], xis[ok]) if ok.sum() >= 3 else (float("nan"), float("nan"))
        fig, ax = plt.subplots(figsize=(4.4, 3.8))
        ax.loglog(ts, xis, "o", ms=4, color="#18181b", label="ξ(t), sim")
        if np.isfinite(inv_z):
            ax.loglog(ts[ok], A * ts[ok] ** inv_z, color="#dc2626", lw=2,
                      label=f"fit 1/z = {inv_z:.2f}  (z = {1 / inv_z:.2f})")
        ax.axhline(1500, color="#a1a1aa", ls=":", lw=1)
        ax.text(ts[-1], 1500 * 1.1, "Salditt A: ξ ≈ 1500 Å", fontsize=7, color="#71717a", ha="right")
        ax.set_xlabel("t, film thickness (Å)")
        ax.set_ylabel("ξ, lateral correlation length (Å)")
        ax.legend(fontsize=7, loc="lower right")
        fig.tight_layout()
        xi_plot.object = fig
        plt.close(fig)

        if np.isfinite(slope):
            ledger.set("psd", f"{-slope:.2f} ({_short(m)})")
        if np.isfinite(inv_z):
            ledger.set("z_growth", f"{1 / inv_z:.2f} ({_short(m)})")
        status.object = (
            f"Box {L:.0f} Å · {p.n_real} realisations · {time.perf_counter() - t0:.2f} s. "
            "ξ is where the height autocorrelation falls to half."
        )

    _wire(widgets, refresh)
    refresh()
    controls = pn.Row(
        pn.Column(model, seed, width=240),
        pn.Column(nu, kappa, D, width=280),
        sizing_mode="stretch_width",
    )
    return controls, status, _two_plots(psd_plot, xi_plot)


# --- stage 3: multilayer growth ---------------------------------------------------

STACK_PRESETS = {
    # d_Si, d_W, nu_Si, nu_W, lambda, D  (Salditt Table II and Sec. IV)
    "Sample A · low Ar (EW)": (68.5, 28.5, 8.4, 0.0, 0.0, 4.0),
    "Sample D · low Ar (EW)": (37.0, 51.0, 4.0, 3.0, 0.0, 4.0),
    "Sample E · bias (EW)": (59.0, 21.0, 4.0, 3.0, 0.0, 4.0),
    "Thermalized · C-like (KPZ)": (43.0, 37.0, 1.0, 1.0, 3.0, 4.0),
}


def _stage_stack(ledger: Ledger):
    preset = pn.widgets.Select(name="Preset", options=list(STACK_PRESETS), value=list(STACK_PRESETS)[0])
    nu_si = pn.widgets.FloatSlider(name="ν_Si (Å)", start=0.0, end=20.0, step=0.2, value=8.4)
    nu_w = pn.widgets.FloatSlider(name="ν_W (Å)", start=0.0, end=20.0, step=0.2, value=0.0)
    lam = pn.widgets.FloatSlider(name="λ, KPZ", start=0.0, end=4.0, step=0.25, value=0.0)
    nbl = pn.widgets.IntSlider(name="Bilayers", start=6, end=40, step=2, value=30)
    exag = pn.widgets.FloatSlider(name="Vertical exaggeration ×", start=1.0, end=10.0, step=0.5, value=3.0)
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000, width=90)
    widgets = [nu_si, nu_w, lam, nbl, exag, seed]
    tem_plot, xi_plot = _mpl(), _mpl()
    status = _md("")
    geom = {"d_si": 68.5, "d_w": 28.5, "D": 4.0}

    def apply_preset(*_):
        d_si, d_w, a, b, l, D = STACK_PRESETS[preset.value]
        geom.update(d_si=d_si, d_w=d_w, D=D)
        nu_si.value, nu_w.value, lam.value = a, b, l
        refresh_d()

    def refresh():
        t0 = time.perf_counter()
        kpz = lam.value > 0
        sp = gr.StackParams(
            d_si=geom["d_si"], d_w=geom["d_w"], nu_si=float(nu_si.value), nu_w=float(nu_w.value),
            lam=float(lam.value), D=geom["D"], n_bilayers=int(nbl.value) if not kpz else min(int(nbl.value), 16),
            N=256 if kpz else 512, dx=4.0, seed=int(seed.value), n_real=2 if kpz else 12,
        )
        try:
            st = gr.grow_stack(sp)
        except RuntimeError as err:
            status.object = f"**Growth failed:** {err}"
            return
        nu_floor = gr.kpz_nu_min(sp.lam)
        floored = kpz and min(sp.nu_si, sp.nu_w) < nu_floor

        # TEM-like cross-section of realisation 0: top 8 bilayers, ~800 Å wide
        x = st.x
        nshow = min(len(x), int(800 / sp.dx))
        x = x[:nshow]
        fig, ax = plt.subplots(figsize=(6.2, 4.0))
        e = float(exag.value)
        k0 = max(0, len(st.z0) - 17)
        z = [st.z0[k] + e * st.h[k, 0, :nshow] for k in range(k0, len(st.z0))]
        for k in range(len(z) - 1):
            mat = st.top[k0 + k]
            ax.fill_between(x, z[k], z[k + 1], color=SI_COLOR if mat == "Si" else W_COLOR,
                            alpha=0.9 if mat == "W" else 0.6, lw=0)
        ax.set_xlim(x[0], x[-1])
        ax.set_ylim(min(zz.min() for zz in z) - 10, z[-1].max() + 20)
        ax.set_xlabel("x (Å)")
        ax.set_ylabel("z (Å)")
        ax.set_title(f"Top 8 bilayers, heights × {e:g} (light: Si, dark: W)", fontsize=9)
        ax.grid(False)
        fig.tight_layout()
        tem_plot.object = fig
        plt.close(fig)

        q, xi, dz = gr.xi_perp_measured(st)
        ok = np.isfinite(xi)
        zfit, A = fit_slope(q[ok], xi[ok]) if ok.sum() >= 3 else (float("nan"), float("nan"))
        fig, ax = plt.subplots(figsize=(4.6, 4.0))
        ax.loglog(q[ok], xi[ok], "o", ms=3, color="#18181b", label="ξ⊥(q), sim")
        qq = np.geomspace(2e-3, 0.5, 100)
        if sp.nu_mean > 0:
            ax.loglog(qq, 1 / (sp.nu_mean * qq**2), color="#2563eb", lw=1.2,
                      label=f"1/(ν̄q²), ν̄ = {sp.nu_mean:.1f} Å")
        ax.loglog(qq, 235 * (0.1 / qq) ** 1.37, color="#d97706", ls="--", lw=1, label="paper, sample C")
        if np.isfinite(zfit):
            ax.loglog(q[ok], A * q[ok] ** zfit, color="#dc2626", lw=2, label=f"fit z = {-zfit:.2f}")
        ax.axhline(sp.period, color="#a1a1aa", lw=1, ls=":")
        ax.text(qq[-1], sp.period * 1.15, "one bilayer", ha="right", fontsize=7, color="#71717a")
        ax.axhline(st.z0[-1], color="#a1a1aa", lw=1, ls=":")
        ax.text(qq[-1], st.z0[-1] * 1.15, "whole stack", ha="right", fontsize=7, color="#71717a")
        ax.set_ylim(10, 1e5)
        ax.set_xlim(qq[0], qq[-1])
        ax.set_xlabel("q (Å⁻¹)")
        ax.set_ylabel("ξ⊥, vertical correlation length (Å)")
        ax.legend(fontsize=7, loc="lower left")
        fig.tight_layout()
        xi_plot.object = fig
        plt.close(fig)

        if np.isfinite(zfit):
            ledger.set("z_rep", f"{-zfit:.2f} ({'KPZ' if kpz else 'EW'})")
        status.object = (
            f"[Si {sp.d_si:g} / W {sp.d_w:g} Å] × {sp.n_bilayers} · top σ = {st.h[-1].std():.1f} Å · "
            f"ξ⊥ from the replication over one bilayer, top half of the stack · "
            + (f"**KPZ at λ = {sp.lam:g} needs ν ≥ {nu_floor:.2f} Å to stay stable, so smaller ν was raised to it** · "
               if floored else "")
            + f"{time.perf_counter() - t0:.2f} s"
        )

    refresh_d = debounced(refresh)
    preset.param.watch(apply_preset, "value")
    _wire(widgets, refresh)
    refresh()
    controls = pn.Row(
        pn.Column(preset, nbl, seed, width=260),
        pn.Column(nu_si, nu_w, lam, exag, width=280),
        sizing_mode="stretch_width",
    )
    return controls, status, _two_plots(tem_plot, xi_plot)


# --- stage 4: one line --------------------------------------------------------------


def _qmap_axes(ax, qx, qz, I, title):
    shown = (qx >= -0.3) & (qx <= 0.3)
    Z = np.log10(np.maximum(I[:, shown], 1e-12))
    vmax = np.nanpercentile(Z, 99.5)
    ax.pcolormesh(qx[shown], qz, Z, shading="auto", cmap="magma", vmin=vmax - 5, vmax=vmax)
    lim = ml.in_plane_limit(qz)
    ax.plot(lim, qz, "--", color="#e4e4e7", lw=0.8)
    ax.plot(-lim, qz, "--", color="#e4e4e7", lw=0.8)
    ax.set_xlabel("q_x (Å⁻¹)")
    ax.set_ylabel("q_z (Å⁻¹)")
    ax.set_title(title, fontsize=9)
    ax.grid(False)


def _stage_line(ledger: Ledger):
    mat = pn.widgets.Select(name="Material below", options=["Si", "W"], value="W")
    T = pn.widgets.DiscreteSlider(name="Grown thickness (Å)", options=[100, 300, 1000, 3000, 10000], value=3000)
    nu = pn.widgets.FloatSlider(name="ν, relaxation (Å)", start=1.0, end=40.0, step=0.5, value=8.4)
    scan = pn.widgets.RadioButtonGroup(name="Scan", options=["Specular", "Transverse cut"], value="Specular")
    qz_cut = pn.widgets.FloatSlider(name="q_z of the cut (Å⁻¹)", start=0.05, end=0.6, step=0.01, value=0.15)
    refr = pn.widgets.Checkbox(name="refraction (exact Parratt)", value=True)
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000, width=90)
    widgets = [mat, T, nu, scan, qz_cut, refr, seed]
    map_plot, scan_plot = _mpl(), _mpl()
    status = _md("")

    def refresh():
        t0 = time.perf_counter()
        p = gr.GrowthParams(nu=float(nu.value), D=4.0, N=1024, dx=4.0, seed=int(seed.value), n_real=12)
        run = gr.grow(p, [float(T.value)])
        h = run.h[0]
        sigma = float(h.std())
        qz = np.linspace(0.01, 0.7, 140)
        qx, qz, I_spec, I_diff = ml.born_map(h[None], [1.0], qz, p.dx)
        delta = OPTICS[mat.value]["delta"]
        beta = OPTICS[mat.value]["beta"]
        qc = ml.q_c(delta)

        fig, ax = plt.subplots(figsize=(5.0, 4.0))
        _qmap_axes(ax, qx, qz, I_diff, "Diffuse intensity, log₁₀ (dashed: in-plane reach)")
        ax.axvline(0, color="#38bdf8", lw=1.5)
        ax.text(0.005, qz[-1] * 0.96, "specular rod", color="#38bdf8", fontsize=7, va="top")
        if scan.value == "Transverse cut":
            ax.axhline(float(qz_cut.value), color="#22c55e", lw=1)
        fig.tight_layout()
        map_plot.object = fig
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(4.8, 4.0))
        if scan.value == "Specular":
            qs = np.geomspace(0.01, 0.7, 300)
            damp = ml.specular_ratio(h[None], [1.0], qs, p.dx)
            # |<e^{i q_z h}>|^2 has a floor ~ (independent patches)^-1 = xi / (L * n_real)
            xi_l = gr.correlation_length(h, p.dx)
            floor = max(xi_l, p.dx) / (p.N * p.dx * p.n_real)
            good = damp > 10 * floor
            R_sim = ml.fresnel_born(qs, delta) * damp
            ax.loglog(qs[good][::6], R_sim[good][::6], "o", ms=3, color="#18181b", label="Born, simulated line")
            ax.loglog(qs, ml.fresnel_born(qs, delta), "--", color="#a1a1aa", lw=1, label="(q_c/2q_z)⁴, flat")
            ax.loglog(qs, ml.fresnel_born(qs, delta) * np.exp(-qs**2 * sigma**2), color="#2563eb", lw=1.2,
                      label=f"× e^(−q_z²σ²), σ = {sigma:.1f} Å")
            if refr.value:
                sub = dict(delta=delta, beta=beta, sigma=sigma)
                ax.loglog(qs, ml.parratt(qs, [], sub), color="#dc2626", lw=1.2, label="exact (Parratt + Névot–Croce)")
            ax.axvline(qc, color="#a1a1aa", lw=1, ls=":")
            ax.text(qc * 1.05, 2e-9, "q_c", fontsize=7, color="#71717a")
            # power law of the specular once the line's own Debye-Waller factor is divided out
            m = good & (qs >= 1.5 * qc)
            n, _ = fit_slope(qs[m], R_sim[m] * np.exp(qs[m] ** 2 * sigma**2))
            if np.isfinite(n):
                ledger.set("fresnel", f"{-n:.2f}")
                ax.set_title(f"R · e^(+q_z²σ²) falls as q_z^{n:.2f}", fontsize=9)
            ax.set_ylim(1e-10, 5)
            ax.set_xlabel("q_z (Å⁻¹)")
            ax.set_ylabel("R")
        else:
            iz = int(np.argmin(np.abs(qz - qz_cut.value)))
            q_, P_ = run.psd(0)
            pos = qx > 0
            qb, Ib = gr.log_bin(qx[pos], I_diff[iz, pos], 40)
            ax.loglog(qb, Ib, "o", ms=3, color="#18181b", label=f"diffuse at q_z = {qz[iz]:.2f}")
            dw = np.exp(-qz[iz] ** 2 * sigma**2)
            ax.loglog(q_, dw * P_, color="#2563eb", lw=1, alpha=0.6, label="e^(−q_z²σ²) P(q_x)  (stage 2)")
            n, A = fit_slope(qb, Ib, 0.02, 0.3)
            if np.isfinite(n):
                ax.loglog(qb[(qb >= 0.02) & (qb <= 0.3)], A * qb[(qb >= 0.02) & (qb <= 0.3)] ** n,
                          color="#dc2626", lw=2, label=f"fit slope {n:.2f}")
                ledger.set("diff_line", f"{-n:.2f} (q_zσ = {qz[iz] * sigma:.1f})")
            ax.set_xlabel("q_x (Å⁻¹)")
            ax.set_ylabel("I_diff (arb.)")
            ax.set_title(f"q_zσ = {qz[iz] * sigma:.2f}", fontsize=9)
        ax.legend(fontsize=7, loc="lower left")
        fig.tight_layout()
        scan_plot.object = fig
        plt.close(fig)

        qz_cut.visible = scan.value == "Transverse cut"
        refr.visible = scan.value == "Specular"
        status.object = (
            f"Vacuum above {mat.value}, q_c = {qc:.3f} Å⁻¹ (Cu Kα) · σ = {sigma:.1f} Å · "
            f"{p.n_real} lines of {p.N * p.dx:.0f} Å · {time.perf_counter() - t0:.2f} s"
        )

    _wire(widgets, refresh)
    refresh()
    controls = pn.Row(
        pn.Column(mat, T, nu, seed, width=260),
        pn.Column(scan, qz_cut, refr, width=300),
        sizing_mode="stretch_width",
    )
    return controls, status, _two_plots(map_plot, scan_plot, ("1 1 360px", "1 1 340px"))


# --- stage 5: Bragg sheets -----------------------------------------------------------

DELTA = {"Si": OPTICS["Si"]["delta"], "W": OPTICS["W"]["delta"], "vacuum": 0.0,
         "substrate": OPTICS["Si substrate"]["delta"]}
ABSORB = 0.0011  # Å^-1, Im(q_z) from Salditt Sec. IV


def _contrasts(top):
    return [DELTA[a] - DELTA["substrate" if k == 0 else top[k - 1]] for k, a in enumerate(top)]


def _stage_sheets(ledger: Ledger):
    preset = pn.widgets.Select(name="Preset", options=list(STACK_PRESETS), value=list(STACK_PRESETS)[0])
    view = pn.widgets.RadioButtonGroup(name="Map", options=["One sample", "Ensemble average"], value="One sample")
    right = pn.widgets.RadioButtonGroup(name="Plot", options=["Sheet width", "Zone integral"], value="Sheet width")
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000, width=90)
    widgets = [preset, view, right, seed]
    map_plot, side_plot = _mpl(), _mpl()
    status = _md("")

    def refresh():
        t0 = time.perf_counter()
        d_si, d_w, nsi, nw, lam, D = STACK_PRESETS[preset.value]
        kpz = lam > 0
        sp = gr.StackParams(d_si=d_si, d_w=d_w, nu_si=nsi, nu_w=nw, lam=lam, D=D,
                            n_bilayers=16 if kpz else 30, N=256 if (kpz or in_pyodide()) else 512, dx=4.0,
                            seed=int(seed.value), n_real=2 if kpz else (3 if in_pyodide() else 6))
        st = gr.grow_stack(sp)
        z = st.z0[:, None, None] + st.h
        dr = _contrasts(st.top)
        qz = np.linspace(0.02, 0.45, 240 if in_pyodide() else 360)
        qx, qz, _, I_one = ml.born_map(z, dr, qz, sp.dx, absorb=ABSORB)
        sigma = float(st.h[-1].std())

        # ensemble average (Eq. 2) with the stack's xi_perp: EW 1/(nu q^2), or the paper's C law
        if kpz:
            xi_fn = lambda q: 235.0 * (0.1 / np.maximum(q, 1e-6)) ** 1.37  # noqa: E731
            order, xi_label = 1, "paper's C law, 235 Å (0.1/q)^1.37"
        else:
            xi_fn = lambda q: 1.0 / (sp.nu_mean * np.maximum(q, 1e-6) ** 2)  # noqa: E731
            order, xi_label = 2, f"EW, 1/(ν̄q²), ν̄ = {sp.nu_mean:.1f} Å"
        qp, P = ml.self_psd(z, dr, sp.dx, ABSORB)
        qpb, Pb = gr.log_bin(qp, P, 40)
        P_of = lambda q: np.exp(np.interp(np.log(np.abs(q) + 1e-9), np.log(qpb), np.log(Pb)))  # noqa: E731
        qx_e = qx[(qx > 0) & (qx <= 0.4)]
        S = ml.ensemble_sheets(st.z0, dr, qx_e, qz, xi_fn, ABSORB)

        fig, ax = plt.subplots(figsize=(5.0, 4.0))
        if view.value == "One sample":
            _qmap_axes(ax, qx, qz, I_one, "One simulated stack: diffuse, log₁₀")
        else:
            I_ens = P_of(qx_e)[None, :] * S * np.exp(-qz[:, None] ** 2 * sigma**2) / qz[:, None] ** 2
            full = np.concatenate([I_ens[:, ::-1], I_ens], axis=1)
            _qmap_axes(ax, np.concatenate([-qx_e[::-1], qx_e]), qz, full, "Ensemble average (Eq. 2), log₁₀")
        ax.set_xlim(-0.15, 0.15)
        for n in range(1, 5):
            ax.axhline(2 * np.pi * n / sp.period, color="#e4e4e7", lw=0.5, ls=":")
        fig.tight_layout()
        map_plot.object = fig
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(4.8, 4.0))
        if right.value == "Sheet width":
            fw_e = ml.sheet_widths_smooth(qx_e, qz, S, sp.period, order)
            zfit, used, par = ml.sheet_exponent(qx_e, fw_e, sp.period)
            qs, fs = ml.sheet_widths(qx, qz, I_one, sp.period, order, nbins=24)
            ax.loglog(qs, fs, "o", ms=3, color="#a1a1aa", label="one sample (Lorentz fits)")
            ax.loglog(qx_e, fw_e, "-", color="#18181b", lw=1.2, label=f"ensemble, sheet {'I' * order}")
            if par is not None:
                w0, a, zz = par
                qq = qx_e[used]
                ax.loglog(qq, w0 + a * qq**zz, color="#dc2626", lw=2.5, alpha=0.7,
                          label=f"w₀ + a q^z, z = {zz:.2f}")
                ax.axhline(w0, color="#a1a1aa", lw=1, ls=":")
                ledger.set("z_fwhm", f"{zz:.2f} ({'thermalized' if kpz else 'EW'})")
            ax.axhline(np.pi / sp.period, color="#d97706", lw=1, ls="--")
            ax.text(qx_e[-1], np.pi / sp.period * 1.1, "half a zone: sheets merge", fontsize=7,
                    color="#d97706", ha="right")
            ax.set_xlabel("q_x (Å⁻¹)")
            ax.set_ylabel("sheet FWHM in q_z (Å⁻¹)")
            ax.set_title(f"Sheet {'I' * order} width (Salditt Fig. 6)", fontsize=9)
        else:
            qzone, Z = ml.zone_integral(qx, qz, I_one, sp.period, 2)
            qb, Zb = gr.log_bin(qzone, Z, 36)
            ax.loglog(qb, Zb, "o", ms=3, color="#18181b", label="∫ over zone 2 (one sample)")
            k = np.argmin(np.abs(qpb - 0.03))
            j = np.argmin(np.abs(qb - 0.03))
            ax.loglog(qpb, Pb * Zb[j] / Pb[k], color="#2563eb", lw=1.2, label="mean self-spectrum of the interfaces")
            n, A = fit_slope(qb, Zb, 0.005, 0.1)
            if np.isfinite(n):
                m = (qb >= 0.005) & (qb <= 0.1)
                ax.loglog(qb[m], A * qb[m] ** n, color="#dc2626", lw=2, label=f"fit slope {n:.2f}")
                ledger.set("zone", f"{-n:.2f} ({'thermalized' if kpz else 'EW'}, 1D)")
            ax.set_xlabel("q_x (Å⁻¹)")
            ax.set_ylabel("zone-integrated intensity (arb.)")
            ax.set_title("Integration method (Salditt Sec. V)", fontsize=9)
        ax.legend(fontsize=7, loc="lower left" if right.value == "Zone integral" else "lower right")
        fig.tight_layout()
        side_plot.object = fig
        plt.close(fig)

        status.object = (
            f"[Si {sp.d_si:g} / W {sp.d_w:g} Å] × {sp.n_bilayers}, d = {sp.period:g} Å · "
            f"absorption Im q_z = {ABSORB} Å⁻¹ · ensemble ξ⊥: {xi_label} · "
            f"{time.perf_counter() - t0:.2f} s"
        )

    _wire(widgets, refresh)
    refresh()
    controls = pn.Row(
        pn.Column(preset, seed, width=260),
        pn.Column(view, right, width=300),
        sizing_mode="stretch_width",
    )
    return controls, status, _two_plots(map_plot, side_plot, ("1 1 360px", "1 1 340px"))


# --- stage 6: 2D surfaces -----------------------------------------------------------


def _stage_surface(ledger: Ledger):
    fam = pn.widgets.Select(name="Interface", options=["2D Edwards–Wilkinson (log)", "Self-affine"],
                            value="2D Edwards–Wilkinson (log)")
    sigma = pn.widgets.FloatSlider(name="σ, rms roughness (Å)", start=2.0, end=12.0, step=0.5, value=7.0)
    H = pn.widgets.FloatSlider(name="H, Hurst exponent", start=0.1, end=0.9, step=0.05, value=0.7)
    xi = pn.widgets.FloatSlider(name="ξ, correlation length (Å)", start=50.0, end=1500.0, step=25.0, value=150.0)
    qz = pn.widgets.FloatSlider(name="q_z (Å⁻¹) — 0.13 is sample A's sheet II", start=0.03, end=0.4,
                                step=0.01, value=0.13)
    right = pn.widgets.RadioButtonGroup(name="Plot", options=["S(q∥)", "γ map"], value="S(q∥)")
    seed = pn.widgets.IntInput(name="seed", value=1, start=0, end=10_000, width=90)
    widgets = [fam, sigma, H, xi, qz, right, seed]
    left_plot, right_plot = _mpl(), _mpl()
    status = _md("")
    N, dx, n_real = (256, 8.0, 3) if in_pyodide() else (512, 4.0, 5)

    def refresh():
        t0 = time.perf_counter()
        log = fam.value.startswith("2D")
        H.visible = xi.visible = not log
        sg = float(sigma.value)
        if log:  # EW grown to sample A's thickness, scaled to sigma (linear: same as changing D)
            hs = [gr.ew_surface_2d(N, dx, t=5800.0, nu=8.4, D=4.0, seed=int(seed.value) + k) for k in range(n_real)]
            sc = sg / np.mean([h.std() for h in hs])
            hs = [h * sc for h in hs]
        else:
            hs = [gr.self_affine_surface_2d(N, dx, sg, float(xi.value), float(H.value), int(seed.value) + k)
                  for k in range(n_real)]
        r, g = gr.radial_g(hs[0], dx)
        B = gr.log_slope_B(r, g, 3 * dx, 50 * dx)
        q = float(qz.value)
        Sq = gr.phase_screen_S(hs, q)
        qb, Sb = gr.radial_average(Sq, dx, 40)
        lo, hi = 0.03, min(0.4, 0.4 * np.pi / dx)
        gam, A = fit_slope(qb, Sb, lo, hi)
        gam = -gam

        fig, (a0, a1) = plt.subplots(1, 2, figsize=(6.4, 3.4), gridspec_kw={"width_ratios": [1, 1.3]})
        crop = hs[0][: int(600 / dx), : int(600 / dx)]
        a0.imshow(crop, cmap="cividis", extent=[0, crop.shape[1] * dx, 0, crop.shape[0] * dx], origin="lower")
        a0.set_title("h(x, y), 600 Å", fontsize=9)
        a0.set_xlabel("x (Å)")
        a0.set_ylabel("y (Å)")
        a0.grid(False)
        a1.semilogx(r, g, "o", ms=3, color="#18181b", label="g(r), sim")
        if np.isfinite(B):
            rr = r[(r >= 3 * dx) & (r <= 50 * dx)]
            c = np.mean(g[(r >= 3 * dx) & (r <= 50 * dx)] - 2 * B * np.log(rr))
            a1.semilogx(rr, 2 * B * np.log(rr) + c, color="#2563eb", lw=1.5, label=f"2B ln r, B = {B:.1f} Å²")
        a1.set_xlabel("r (Å)")
        a1.set_ylabel("g(r) = ⟨(h(r) − h(0))²⟩ (Å²)")
        a1.set_title("Height difference, log-r axis", fontsize=9)
        a1.legend(fontsize=7, loc="upper left")
        fig.tight_layout()
        left_plot.object = fig
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(4.8, 3.9))
        if right.value == "S(q∥)":
            ax.loglog(qb, Sb, "o", ms=3, color="#18181b", label=f"diffuse, q_z = {q:.2f} (q_zσ = {q * sg:.2f})")
            if np.isfinite(gam):
                m = (qb >= lo) & (qb <= hi)
                ax.loglog(qb[m], A * qb[m] ** (-gam), color="#dc2626", lw=2, label=f"fit γ = {gam:.2f}")
            th = 2 - q**2 * B if log else 2 + 2 * float(H.value)
            k = len(qb) // 2
            _guide(ax, qb, -th, qb[k], Sb[k] * 3, f"theory γ = {th:.2f}", color="#2563eb")
            ax.set_xlabel("q∥ (Å⁻¹)")
            ax.set_ylabel("S(q∥) (arb.)")
            ax.set_title("Diffuse intensity of the 2D surface", fontsize=9)
            ax.legend(fontsize=7, loc="lower left")
        else:
            x = np.linspace(0, 1.4, 50)
            ax.plot(x, 2 - x, color="#2563eb", lw=1.5, label="log: γ = 2 − q_z²B")
            for hh in (0.1, 0.3, 0.5, 0.7, 1.0):
                ax.axhline(2 + 2 * hh, color="#d97706", lw=0.8, ls="--")
                ax.text(1.38, 2 + 2 * hh + 0.04, f"H = {hh:g}", fontsize=7, color="#d97706", ha="right")
            ax.axhspan(2, 4.2, color="#fef3c7", alpha=0.5, lw=0)
            ax.text(0.02, 3.6, "self-affine region (γ ≥ 2)", fontsize=7, color="#92400e")
            for name, d in PAPER_GAMMA_POINTS.items():
                xx = d["qz"] ** 2 * d["sigma"] ** 2 / 2
                ax.plot(xx, d["gamma"], "s", ms=7, color="#16a34a")
                ax.text(xx + 0.02, d["gamma"] - 0.12, name, fontsize=8, color="#16a34a")
            ax.plot([0.03], [3.4], "s", ms=7, color="#dc2626")
            ax.text(0.06, 3.32, "C (H = 0.7)", fontsize=8, color="#dc2626")
            if np.isfinite(gam):
                xx = q**2 * B if log else 0.0
                ax.plot([xx], [gam], "o", ms=8, mfc="none", mec="#18181b", mew=1.5, label="this sim")
            ax.set_xlim(0, 1.4)
            ax.set_ylim(0.6, 4.2)
            ax.set_xlabel("q_z² B   (paper: q_z²σ²/2)")
            ax.set_ylabel("γ")
            ax.set_title("Salditt's samples: squares · this sim: circle", fontsize=9)
            ax.legend(fontsize=7, loc="lower left")
        fig.tight_layout()
        right_plot.object = fig
        plt.close(fig)

        if np.isfinite(gam):
            ledger.set("gamma", f"{gam:.2f} ({'log' if log else f'H = {H.value:g}'}, q_z = {q:.2f})")
            ledger.set("long", f"≈ {1 + gam:.1f} (from γ)")
        status.object = (
            f"{n_real} surfaces of {N}² × {dx:g} Å · σ = {sg:g} Å · "
            f"B from g(r) = {B:.1f} Å² (Salditt's convention B = σ²/2 = {sg**2 / 2:.1f}) · "
            f"{time.perf_counter() - t0:.2f} s"
        )

    _wire(widgets, refresh)
    refresh()
    controls = pn.Row(
        pn.Column(fam, sigma, H, xi, width=280),
        pn.Column(qz, right, seed, width=300),
        sizing_mode="stretch_width",
    )
    return controls, status, _two_plots(left_plot, right_plot, ("3 1 420px", "2 1 320px"))


# --- stage 7: Salditt's samples -------------------------------------------------------

PAPER_BRAGG1 = {"A": 84, "B": 82, "C": 40, "D": 70, "E": 85}


def _ba_results():
    """Precomputed BornAgain results (tools/precompute_wsi_bornagain.py), or {}."""
    for base in (Path(__file__).resolve().parent / "data", Path("data")):
        f = base / "wsi_bornagain.npz"
        if f.is_file():
            with np.load(f) as z:
                return {k: z[k] for k in z.files}
    return {}


def _wsi_model(p: ws.WSiParams):
    """Interface heights, contrasts, xi_perp(q), P(q), sigma for the numpy model of a sample."""
    layers = p.layers()[::-1]  # bottom-up
    z0, top, z = [0.0], [], 0.0
    for lay in layers:
        z += lay["d"]
        z0.append(z)
    names = [lay["name"].split()[0] for lay in layers]  # "SiO2 cap" -> "SiO2"
    delta = {"Si": OPTICS["Si"]["delta"], "W": OPTICS["W"]["delta"], "vacuum": 0.0,
             "substrate": OPTICS["Si substrate"]["delta"]}
    for lay in layers:
        if lay["name"].startswith("SiO2"):
            delta["SiO2"] = lay["delta"]
    top = names + ["vacuum"]
    dr = [delta[a] - delta["substrate" if k == 0 else top[k - 1]] for k, a in enumerate(top)]
    v = ws.PAPER_VALUES[p.sample]

    def xi_fn(q):
        q = np.maximum(np.abs(q), 1e-5)
        return ws.xi_perp(p, 1.0) * q ** -(2.0 if "nu" in v else v["power"])

    xi = v["xi"]
    if v["hurst"] >= 0.5:
        P_fn = lambda q: (1 + (np.abs(q) * xi) ** 2) ** (-(1 + v["hurst"]))  # noqa: E731
    else:  # logarithmic: q^-2 above 1/xi
        P_fn = lambda q: 1.0 / (q**2 + xi**-2)  # noqa: E731
    sigma = 0.5 * (v["sig_si"] + v["sig_w"])
    return np.array(z0), dr, xi_fn, P_fn, sigma


def _stage_salditt(ledger: Ledger):
    sample = pn.widgets.Select(
        name="Sample", options={f"{k} · {ws.DEPOSITION[k]}": k for k in ws.SAMPLES}, value="A"
    )
    view = pn.widgets.RadioButtonGroup(name="View", options=["Specular", "Off-specular map", "Power laws"],
                                       value="Specular")
    widgets = [sample, view]
    main_plot = _mpl()
    table = pn.pane.HTML(sizing_mode="stretch_width", stylesheets=[TABLE_CSS])
    status = _md("")
    ba_data = _ba_results()

    def summary_rows():
        rows = []
        for s in ws.SAMPLES:
            p = ws.WSiParams(sample=s)
            z0, dr, xi_fn, P_fn, sigma = _wsi_model(p)
            qz = np.linspace(0.02, 0.45, 600)
            qx = np.geomspace(2e-3, 0.4, 40)
            order = 1 if s == "C" else 2
            S = ml.ensemble_sheets(z0, dr, qx, qz, xi_fn, ABSORB)
            fw = ml.sheet_widths_smooth(qx, qz, S, p.period, order)
            zz, _, _ = ml.sheet_exponent(qx, fw, p.period)
            qs = np.linspace(0.01, 0.4, 3000)
            R = ml.parratt(qs, p.layers(), p.substrate_layer())
            q1 = 2 * np.pi / p.period
            m = (qs > q1) & (qs < 1.4 * q1)
            v = ws.PAPER_VALUES[s]
            q2 = 4 * np.pi / p.period
            if v["hurst"] >= 0.5:
                g_model, n_long = f"{2 + 2 * v['hurst']:.1f} (H = {v['hurst']:g})", f"{3 + 2 * v['hurst']:.1f}"
            else:
                g = 2 - (q2 * sigma) ** 2 / 2
                g_model, n_long = f"{g:.2f} (log, σ = {sigma:g} Å)", f"≈ {1 + g:.1f}"
            pg = PAPER_GAMMA_POINTS.get(s)
            rows.append(
                f"<tr><td><b>{s}</b></td><td>{R[m].max() * 100:.0f} % / {PAPER_BRAGG1[s]} %</td>"
                f"<td>{zz:.2f} / {'1.37' if s == 'C' else ('2 ± 0.2' if s != 'B' else 'not evaluated')}</td>"
                f"<td>{g_model} / {pg['gamma'] if pg else 'H = 0.7'}</td>"
                f"<td>{n_long} / {'4–4.5' if s == 'C' else ('2.5–3' if s == 'A' else '—')}</td>"
                f"<td>{v['xi']:g} Å</td></tr>"
            )
        return (
            "<table class='cs-table'><thead><tr><th>Sample</th><th>1st Bragg peak, model / paper</th>"
            "<th>Sheet z, model / paper</th><th>γ, model / paper</th><th>Long. diffuse n, model / paper</th>"
            "<th>ξ (paper)</th></tr></thead><tbody>" + "".join(rows) + "</tbody></table>"
        )

    cache = {}

    def refresh():
        t0 = time.perf_counter()
        s = sample.value
        p = ws.WSiParams(sample=s)
        z0, dr, xi_fn, P_fn, sigma = _wsi_model(p)
        have_ba = f"{s}_R" in ba_data
        table.visible = view.value == "Power laws"
        main_plot.visible = not table.visible

        if view.value == "Specular":
            qs = np.linspace(0.01, 0.85, 1500)
            R = ml.parratt(qs, p.layers(), p.substrate_layer())
            fig, ax = plt.subplots(figsize=(7.4, 3.9))
            ax.semilogy(qs, R, color="#2563eb", lw=1.1, label="numpy Parratt + Névot–Croce")
            if have_ba:
                ax.semilogy(ba_data[f"{s}_qz"], ba_data[f"{s}_R"], "--", color="#dc2626", lw=1,
                            label="BornAgain (precomputed)")
            qc = ml.q_c(float(np.average([OPTICS["Si"]["delta"], OPTICS["W"]["delta"]],
                                         weights=[p.layers()[1]["d"], p.layers()[0]["d"]])))
            env = (qc / (2 * qs)) ** 4 * np.exp(-(qs**2) * sigma**2)
            # the Fresnel law describes the average film: anchor it between Bragg peaks
            mid = (qs > 2.3 * np.pi / p.period) & (qs < 3.7 * np.pi / p.period)
            scale = np.median(R[mid] / env[mid])
            ax.semilogy(qs, env * scale, ":", color="#18181b", lw=1.2,
                        label=f"∝ q_z⁻⁴ e^(−q_z²σ²) between peaks, σ = {sigma:g} Å")
            for n in range(1, 15):
                ax.axvline(2 * np.pi * n / p.period, color="#e4e4e7", lw=0.6, zorder=0)
            ax.set_ylim(1e-9, 2)
            ax.set_xlabel("q_z (Å⁻¹)")
            ax.set_ylabel("R")
            ax.set_title(f"Sample {s}: {ws.stack_label(p)} (compare Salditt Fig. 1)", fontsize=9)
            ax.legend(fontsize=7, loc="upper right")
        elif view.value == "Off-specular map":
            fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.9), sharey=True)
            qx = np.linspace(-0.003, 0.003, 121)
            qz = np.linspace(0.01, 0.42, 420)
            Sm = ml.ensemble_sheets(z0, dr, qx, qz, xi_fn, ABSORB)
            I = P_fn(qx)[None, :] * Sm / qz[:, None] ** 2  # Eq. (2): small-roughness, no Debye-Waller
            Z = np.log10(np.maximum(I, 1e-300))
            vmax = np.percentile(Z, 99.5)
            axs[0].pcolormesh(qx, qz, Z, shading="auto", cmap="magma", vmin=vmax - 6, vmax=vmax)
            axs[0].set_title("numpy: Born, Eq. (2)", fontsize=9)
            if have_ba:
                QX, QZ = angles_to_q(ba_data[f"{s}_ai"], ba_data[f"{s}_af"])
                Ib = np.log10(np.maximum(ba_data[f"{s}_I"], 1e-30))
                vb = np.percentile(Ib, 99.5)
                axs[1].pcolormesh(QX, QZ, Ib, shading="auto", cmap="magma", vmin=vb - 6, vmax=vb)
                axs[1].set_title("BornAgain: DWBA (precomputed)", fontsize=9)
            else:
                axs[1].text(0.5, 0.5, "run tools/precompute_wsi_bornagain.py", ha="center",
                            transform=axs[1].transAxes, fontsize=8)
            for a in axs:
                a.set_xlim(-0.003, 0.003)
                a.set_xticks([-0.002, 0, 0.002])
                a.set_ylim(0.01, 0.42)
                a.set_xlabel("q_x (Å⁻¹)")
                a.grid(False)
            axs[0].set_ylabel("q_z (Å⁻¹)")
        else:
            if "table" not in cache:
                cache["table"] = summary_rows()
            table.object = cache["table"] + (
                "<p class='cs-desc'>Model γ uses the reflectivity σ (Table II). Salditt reads "
                "γ with a larger σ (7 Å for A and D), arguing that roughness accumulates "
                "toward the top ten bilayers the diffuse scan probes (Sec. V).</p>"
            )
            fig = None
        if fig is not None:
            fig.tight_layout()
            main_plot.object = fig
            plt.close(fig)

        v = ws.PAPER_VALUES[s]
        status.object = (
            f"Sample {s}: {ws.DEPOSITION[s]} · σ_Si {v['sig_si']:g} Å, σ_W {v['sig_w']:g} Å · "
            f"ξ {v['xi']:g} Å · ξ⊥(0.01 Å⁻¹) = {ws.xi_perp(p, 0.01):.0f} Å · "
            f"{'BornAgain data loaded' if have_ba else 'no BornAgain data'} · {time.perf_counter() - t0:.2f} s"
        )

    _wire(widgets, refresh)
    refresh()
    controls = pn.Row(pn.Column(sample, width=320), pn.Column(view, width=380), sizing_mode="stretch_width")
    return controls, status, pn.Column(main_plot, table, sizing_mode="stretch_width")


# --- stage 8: detector to q -----------------------------------------------------------

# delta, beta at Cu K-alpha (1.5406 Å); scaled by lambda^2 for other energies (rough, ignores edges)
DET_MATERIALS = {
    "CuMn (≈ Cu)": (2.45e-5, 5.8e-7),
    "Si": (OPTICS["Si substrate"]["delta"], OPTICS["Si substrate"]["beta"]),
    "W": (OPTICS["W"]["delta"], OPTICS["W"]["beta"]),
}
QZ_COLOR, QPAR_COLOR, QX_COLOR = "#f8fafc", "#22d3ee", "#a3e635"


def _nice_levels(a, n=7):
    from matplotlib.ticker import MaxNLocator

    lo, hi = np.nanmin(a), np.nanmax(a)
    lv = MaxNLocator(n).tick_values(lo, hi)
    return lv[(lv > lo) & (lv < hi)]


def _stage_detector(ledger: Ledger):
    preset = pn.widgets.Select(name="Detector", options=list(det.PRESETS), value="Pilatus 300K")
    energy = pn.widgets.FloatInput(name="Energy (keV)", value=8.0, step=0.1, start=1.0, end=40.0)
    dist = pn.widgets.FloatInput(name="Sample–detector L (mm)", value=1527.0, step=10.0, start=50.0)
    ai = pn.widgets.FloatInput(name="α_i (°)", value=0.5, step=0.02, start=0.0, end=10.0)
    arm = pn.widgets.FloatInput(name="Detector arm elevation (°)", value=0.0, step=0.1)
    bcol = pn.widgets.FloatInput(name="Direct-beam column", value=40.0, step=1.0)
    brow = pn.widgets.FloatInput(name="Direct-beam row", value=605.0, step=1.0)
    srow = pn.widgets.FloatInput(name="Specular row seen on image", value=450.0, step=1.0)
    mat = pn.widgets.Select(name="Material (for α_c)", options=list(DET_MATERIALS), value="CuMn (≈ Cu)")
    xaxis = pn.widgets.RadioButtonGroup(name="Horizontal q", options=["q_∥", "q_y"], value="q_∥")
    frame = pn.widgets.Checkbox(name="toy intensity behind the contours", value=True)
    small = pn.widgets.Checkbox(name="overlay small-angle grid (dashed)", value=False)
    pcol = pn.widgets.IntInput(name="Probe column", value=120, step=5)
    prow = pn.widgets.IntInput(name="Probe row", value=450, step=5)
    widgets = [preset, energy, dist, ai, arm, bcol, brow, srow, mat, xaxis, frame, small, pcol, prow]
    det_plot, q_plot = _mpl(), _mpl()
    status = _md("")
    step = 4 if in_pyodide() else 2

    def refresh():
        t0 = time.perf_counter()
        g = det.DetectorGeometry(
            energy_keV=float(energy.value), distance_mm=float(dist.value), alpha_i_deg=float(ai.value),
            beam_col=float(bcol.value), beam_row=float(brow.value), arm_deg=float(arm.value),
        ).with_preset(preset.value)
        d0, b0 = DET_MATERIALS[mat.value]
        scale = (g.wavelength / 1.5406) ** 2
        delta, beta = d0 * scale, b0 * scale
        alpha_c = float(np.sqrt(2 * delta))
        use_qy = xaxis.value == "q_y"
        xname = "q_y" if use_qy else "q_∥"

        qx, qy, qz, qpar = det.pixel_q(g)
        af, tt = det.pixel_angles(g)
        xq = qy if use_qy else qpar
        img = det.synthetic_frame(g, delta=delta, beta=beta) if frame.value else None

        # --- A: detector in pixel space
        fig, ax = plt.subplots(figsize=(4.6, 5.2))
        if img is not None:
            ax.imshow(np.log10(np.maximum(img, 0.1)), cmap="magma", origin="upper", vmin=-1, vmax=4.3,
                      extent=(-0.5, g.n_cols - 0.5, g.n_rows - 0.5, -0.5), interpolation="nearest")
        else:
            ax.set_facecolor("#18181b")
        sl = (slice(None, None, step), slice(None, None, step))
        R, C = np.mgrid[0 : g.n_rows : step, 0 : g.n_cols : step]
        for arr, color, lw in ((qz, QZ_COLOR, 0.9), (xq, QPAR_COLOR, 0.9), (qx, QX_COLOR, 0.5)):
            a = arr[sl]
            cs = ax.contour(C, R, a, levels=_nice_levels(a), colors=color, linewidths=lw)
            ax.clabel(cs, fontsize=6, fmt=lambda v: f"{v:.3g}")
        afs = af[sl]
        for lvl, label, ls in ((0.0, "horizon", ":"), (alpha_c, "Yoneda", "--")):
            if afs.min() < lvl < afs.max():
                ax.contour(C, R, afs, levels=[lvl], colors="#fb923c", linewidths=1, linestyles=ls)
        rows = det.special_rows(g, alpha_c)
        for name, mk in (("direct beam", "x"), ("specular", "o")):
            ax.plot(g.beam_col, rows[name], mk, mfc="none", color="#ef4444", ms=8, mew=1.5)
        ax.plot(float(pcol.value), float(prow.value), "+", color="#facc15", ms=12, mew=2)
        ax.axhline(float(srow.value), color="#ef4444", lw=0.6, ls=(0, (2, 4)), xmax=0.12)
        ax.set_xlim(-0.5, g.n_cols - 0.5)
        ax.set_ylim(g.n_rows - 0.5, -0.5)
        ax.set_xlabel("column")
        ax.set_ylabel("row")
        ax.set_title(f"Detector: q_z (white), {xname} (cyan), q_x (green) in Å⁻¹\n"
                     "orange: horizon (dotted), Yoneda (dashed)", fontsize=8)
        fig.tight_layout()
        det_plot.object = fig
        plt.close(fig)

        # --- B: detector rows and columns in (x, q_z)
        fig, ax = plt.subplots(figsize=(4.6, 5.2))
        xe = np.linspace(xq.min(), xq.max(), 160)
        ze = np.linspace(qz.min(), qz.max(), 200)
        if img is not None:
            S, N = det.remap_to_q(img, g, xe, ze, "qy" if use_qy else "qpar")
            with np.errstate(invalid="ignore", divide="ignore"):
                M = np.where(N > 0, S / N, np.nan)
            ax.pcolormesh(xe, ze, np.log10(np.maximum(M, 0.1)), cmap="magma", vmin=-1, vmax=4.3, shading="flat")
        else:
            ax.set_facecolor("#18181b")
        sa = det.small_angle_q(g) if small.value else None
        if sa is not None:
            sx = sa[1] if use_qy else np.hypot(sa[0], sa[1])
        n_lines = 12
        for r in np.linspace(0, g.n_rows - 1, n_lines).astype(int):
            ax.plot(xq[r], qz[r], color=QZ_COLOR, lw=0.7)
            if sa is not None:
                ax.plot(sx[r], sa[2][r], color=QZ_COLOR, lw=0.7, ls="--")
        for c in np.linspace(0, g.n_cols - 1, n_lines).astype(int):
            ax.plot(xq[:, c], qz[:, c], color=QPAR_COLOR, lw=0.7)
            if sa is not None:
                ax.plot(sx[:, c], sa[2][:, c], color=QPAR_COLOR, lw=0.7, ls="--")
        for c, r, color in ((0, 0, "#f472b6"), (g.n_cols - 1, 0, "#f472b6")):
            ax.plot(xq[r, c], qz[r, c], "s", color=color, ms=4)
        k = g.k
        ax.axhline(k * np.sin(g.alpha_i), color="#fb923c", lw=1, ls=":")
        ax.axhline(k * (np.sin(alpha_c) + np.sin(g.alpha_i)), color="#fb923c", lw=1, ls="--")
        pq = det.pixel_q(g, float(pcol.value), float(prow.value))
        ax.plot(pq[1] if use_qy else pq[3], pq[2], "+", color="#facc15", ms=12, mew=2)
        ax.set_xlabel(f"{xname} (Å⁻¹)")
        ax.set_ylabel("q_z (Å⁻¹)")
        ax.set_title(f"Same detector in ({xname}, q_z): every {g.n_rows // (n_lines - 1)}th row (white),\n"
                     f"column (cyan); pink squares = top corners", fontsize=8)
        ax.grid(False)
        fig.tight_layout()
        q_plot.object = fig
        plt.close(fig)

        paf, ptt = det.pixel_angles(g, float(pcol.value), float(prow.value))
        top = qz[0]
        L_spec = det.distance_from_specular(g.beam_row, float(srow.value), g.alpha_i_deg, g.pixel_mm) \
            if g.alpha_i_deg > 0 else float("nan")
        status.object = (
            f"λ = {g.wavelength:.4f} Å, k = {k:.3f} Å⁻¹, α_c = {np.degrees(alpha_c):.3f}° ({mat.value}) · "
            f"**probe** ({int(pcol.value)}, {int(prow.value)}): α_f = {np.degrees(paf):.3f}°, "
            f"2θ_f = {np.degrees(ptt):.3f}°,<br>q = ({pq[0]:.2e}, {pq[1]:.4f}, {pq[2]:.4f}) Å⁻¹, "
            f"q_∥ = {pq[3]:.4f} Å⁻¹<br>"
            f"Top row: q_z from {top.min():.4f} to {top.max():.4f} Å⁻¹ "
            f"(spread {100 * (top.max() - top.min()) / top.mean():.2f} %) · "
            f"max |q_x| = {np.abs(qx).max():.2e} vs max |q_y| = {np.abs(qy).max():.3f} Å⁻¹<br>"
            f"specular row {srow.value:g} implies L = {L_spec:.0f} mm (entered {g.distance_mm:.0f}) · "
            f"{time.perf_counter() - t0:.2f} s"
        )

    _wire(widgets, refresh)
    refresh()
    controls = pn.FlexBox(
        pn.Column(preset, energy, dist, ai, arm, width=210),
        pn.Column(bcol, brow, srow, mat, width=210),
        pn.Column(xaxis, frame, small, pcol, prow, width=240),
        flex_wrap="wrap",
        sizing_mode="stretch_width",
    )
    return controls, status, _two_plots(det_plot, q_plot, ("1 1 360px", "1 1 360px"))


def _two_plots(a, b, flex=("3 1 380px", "2 1 300px")):
    return pn.Row(
        pn.Column(a, styles={"flex": flex[0], "min-width": "0"}),
        pn.Column(b, styles={"flex": flex[1], "min-width": "0"}),
        sizing_mode="stretch_width",
        styles={"flex-wrap": "wrap"},
    )


def _short(model: str) -> str:
    return {"random deposition": "RD", "Edwards-Wilkinson": "EW"}.get(model, model)


def _wire(widgets, refresh):
    run = debounced(refresh)
    for wdg in widgets:
        wdg.param.watch(lambda *a, **k: run(), "value")


# --- assembly --------------------------------------------------------------------

BUILDERS = {
    "grow": _stage_grow,
    "spectrum": _stage_spectrum,
    "stack": _stage_stack,
    "line": _stage_line,
    "sheets": _stage_sheets,
    "surface": _stage_surface,
    "salditt": _stage_salditt,
    "detector": _stage_detector,
}


def _stage_page(key: str, ledger: Ledger):
    text = STAGES[key]
    controls, status, plots = BUILDERS[key](ledger)
    intro = pn.Column(
        pn.Row(
            pn.Column(_md(text.lead), styles={"flex": "3 1 380px", "min-width": "0"}),
            pn.Column(_md(text.look), styles={"flex": "2 1 260px", "min-width": "0"}),
            sizing_mode="stretch_width",
            styles={"flex-wrap": "wrap"},
        ),
        pn.Column(_tex(text.eq), sizing_mode="stretch_width", styles={"overflow-x": "auto"}),
        sizing_mode="stretch_width",
    )
    return pn.Column(
        card(text.title, intro, flex="1 1 100%"),
        card("Simulation", controls, status, plots, flex="1 1 100%"),
        sizing_mode="stretch_width",
        margin=0,
    )


def explore_tab():
    keys = list(BUILDERS)
    labels = [STAGES[k].label for k in keys]
    ledger = Ledger()
    strip = pn.widgets.RadioButtonGroup(
        options=labels, value=labels[0], button_type="default", sizing_mode="stretch_width",
        stylesheets=[".bk-btn-group { flex-wrap: wrap; row-gap: 4px; } .bk-btn { flex: 1 0 auto; }"],
    )
    prev_b = pn.widgets.Button(name="← previous", width=110)
    next_b = pn.widgets.Button(name="next →", width=110, button_type="primary")
    pages: dict[str, pn.Column] = {}
    holder = pn.Column(sizing_mode="stretch_width", margin=0)

    def show(*_):
        i = labels.index(strip.value)
        k = keys[i]
        if k not in pages:
            pages[k] = _stage_page(k, ledger)
        holder.objects = [pages[k]]
        prev_b.disabled = i == 0
        next_b.disabled = i == len(keys) - 1

    def step(d):
        i = labels.index(strip.value) + d
        if 0 <= i < len(labels):
            strip.value = labels[i]

    strip.param.watch(show, "value")
    prev_b.on_click(lambda e: step(-1))
    next_b.on_click(lambda e: step(1))
    show()

    nav = pn.Column(
        strip,
        pn.Row(prev_b, pn.HSpacer(), next_b, sizing_mode="stretch_width", margin=0),
        sizing_mode="stretch_width",
        margin=(0, 0, 10, 0),
    )
    ledger_card = card(
        "Power-law ledger",
        ledger.pane,
        description=(
            "Exponents measured in the stages you have visited, beside theory and "
            "Salditt et al., PRB 54, 5860 (1996)."
        ),
        flex="1 1 100%",
    )
    return pn.Column(
        nav,
        holder,
        ledger_card,
        sizing_mode="stretch_width",
        margin=0,
        name="explore",
    )
