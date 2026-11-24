"""Explore tab: from the growth equation to the power laws in Salditt et al. (1996).

Stages add one idea at a time. Each stage is a live numpy sim with its controls
inline; a ledger beside the stages collects the exponents measured so far,
next to theory and the paper's values. Stages build lazily on first visit.
"""

from __future__ import annotations

import time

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

from xray_scattering.sim import growth as gr
from xray_scattering.sim.powerlaws import BETA, fit_slope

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


def _short(model: str) -> str:
    return {"random deposition": "RD", "Edwards-Wilkinson": "EW"}.get(model, model)


def _wire(widgets, refresh):
    run = debounced(refresh)
    for wdg in widgets:
        wdg.param.watch(lambda *a, **k: run(), "value")


# --- assembly --------------------------------------------------------------------

BUILDERS = {
    "grow": _stage_grow,
}


def _stage_page(key: str, ledger: Ledger):
    text = STAGES[key]
    controls, status, plots = BUILDERS[key](ledger)
    intro = pn.Row(
        pn.Column(_md(text.lead), _tex(text.eq), styles={"flex": "3 1 380px", "min-width": "0"}),
        pn.Column(_md(text.look), styles={"flex": "2 1 260px", "min-width": "0"}),
        sizing_mode="stretch_width",
        styles={"flex-wrap": "wrap"},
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
        options=labels, value=labels[0], button_type="default", sizing_mode="stretch_width"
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

    nav = pn.Row(prev_b, strip, next_b, sizing_mode="stretch_width", margin=(0, 0, 10, 0))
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
