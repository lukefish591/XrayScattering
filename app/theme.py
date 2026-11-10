"""shadcn/ui look for the Panel app.

shadcn/ui itself is React + Tailwind and cannot run inside Panel (or Pyodide).
This module ports its design language instead: the zinc token set, radius,
borders, card / button / input / tabs / slider / badge styling, and a matching
matplotlib style. Everything is plain CSS strings, so it works in the local
server and in the static Pyodide build with no CDN.
"""

from __future__ import annotations

import panel as pn
from panel.theme import Native
from panel.viewable import Viewable
from panel.theme.base import Inherit

# shadcn "zinc" light tokens
BACKGROUND = "#fafafa"
FOREGROUND = "#09090b"
CARD = "#ffffff"
MUTED = "#f4f4f5"
MUTED_FG = "#71717a"
BORDER = "#e4e4e7"
PRIMARY = "#18181b"
PRIMARY_FG = "#fafafa"
RING = "#a1a1aa"
ACCENT = "#2563eb"
RADIUS = "8px"
FONT = (
    'Inter, ui-sans-serif, system-ui, -apple-system, "Segoe UI", Roboto, '
    '"Helvetica Neue", Arial, sans-serif'
)
MONO = 'ui-monospace, SFMono-Regular, Menlo, Consolas, monospace'

_VARS = f"""
  --background: {BACKGROUND}; --foreground: {FOREGROUND};
  --card: {CARD}; --muted: {MUTED}; --muted-foreground: {MUTED_FG};
  --border: {BORDER}; --primary: {PRIMARY}; --primary-foreground: {PRIMARY_FG};
  --ring: {RING}; --accent: {ACCENT}; --radius: {RADIUS};
  --font-sans: {FONT}; --font-mono: {MONO};
"""

# Light DOM: page shell, header, sidebar, scrollbars.
GLOBAL_CSS = f"""
:root {{ {_VARS} }}
html, body {{
  background: var(--background) !important;
  color: var(--foreground);
  font-family: var(--font-sans);
  -webkit-font-smoothing: antialiased;
}}
#header, .app-header {{
  background: var(--card) !important;
  color: var(--foreground) !important;
  border-bottom: 1px solid var(--border) !important;
  box-shadow: none !important;
  height: 56px !important;
}}
#header .title, #header .app-header-title, .title {{
  font-family: var(--font-sans) !important;
  font-weight: 600 !important;
  font-size: 15px !important;
  letter-spacing: -0.01em;
  color: var(--foreground) !important;
}}
#sidebar, .sidebar {{
  background: var(--card) !important;
  border-right: 1px solid var(--border) !important;
  box-shadow: none !important;
}}
::-webkit-scrollbar {{ width: 10px; height: 10px; }}
::-webkit-scrollbar-thumb {{
  background: var(--border); border-radius: 999px;
  border: 2px solid transparent; background-clip: content-box;
}}
::-webkit-scrollbar-thumb:hover {{ background: var(--ring); background-clip: content-box; border: 2px solid transparent; }}
"""

# Shadow DOM: applied to every Panel component through the Design modifiers.
COMPONENT_CSS = f"""
:host {{
  font-family: {FONT};
  color: {FOREGROUND};
  --design-primary-color: {PRIMARY};
  --design-primary-text-color: {PRIMARY_FG};
  --design-secondary-color: {MUTED};
  --design-secondary-text-color: {FOREGROUND};
  --design-background-color: {CARD};
  --design-background-text-color: {FOREGROUND};
  --design-surface-color: {CARD};
  --design-surface-text-color: {FOREGROUND};
  --design-border-color: {BORDER};
  --design-input-border-color: {BORDER};
  --design-input-background-color: {CARD};
}}
/* labels */
label, .bk-input-group > label, .bk-slider-title, .bk-input-group > .bk-slider-title {{
  font-family: {FONT};
  font-size: 13px;
  font-weight: 500;
  color: {FOREGROUND};
}}
/* text inputs, selects, textareas */
input.bk-input, select.bk-input, textarea.bk-input, .bk-input {{
  font-family: {FONT};
  font-size: 13px;
  height: 36px;
  padding: 0 12px;
  background: {CARD};
  color: {FOREGROUND};
  border: 1px solid {BORDER};
  border-radius: 6px;
  box-shadow: 0 1px 2px rgba(0,0,0,.04);
  transition: border-color .15s, box-shadow .15s;
}}
textarea.bk-input {{ height: auto; padding: 8px 12px; font-family: {MONO}; font-size: 12px; }}
.bk-input:focus {{
  outline: none;
  border-color: {RING};
  box-shadow: 0 0 0 3px rgba(161,161,170,.35);
}}
/* buttons */
.bk-btn, button.bk-btn {{
  font-family: {FONT};
  font-size: 13px;
  font-weight: 500;
  height: 36px;
  padding: 0 16px;
  border-radius: 6px;
  border: 1px solid {BORDER};
  background: {CARD};
  color: {FOREGROUND};
  box-shadow: 0 1px 2px rgba(0,0,0,.04);
  transition: background .15s, border-color .15s;
}}
.bk-btn:hover {{ background: {MUTED}; }}
.bk-btn:focus-visible {{ outline: none; box-shadow: 0 0 0 3px rgba(161,161,170,.45); }}
.bk-btn-primary {{
  background: {PRIMARY};
  color: {PRIMARY_FG};
  border-color: {PRIMARY};
}}
.bk-btn-primary:hover {{ background: #27272a; border-color: #27272a; }}
/* checkboxes */
input[type="checkbox"] {{ accent-color: {PRIMARY}; width: 16px; height: 16px; }}
/* sliders (noUiSlider) */
.noUi-target {{
  background: {BORDER};
  border: none;
  box-shadow: none;
  height: 6px;
  border-radius: 999px;
}}
.noUi-horizontal {{ height: 6px; }}
.noUi-connects {{ border-radius: 999px; }}
.noUi-connect {{ background: {PRIMARY}; }}
.noUi-horizontal .noUi-handle {{
  width: 16px; height: 16px; right: -8px; top: -5px;
  border-radius: 999px;
  background: {CARD};
  border: 2px solid {PRIMARY};
  box-shadow: 0 1px 3px rgba(0,0,0,.15);
  cursor: grab;
}}
.noUi-handle::before, .noUi-handle::after {{ display: none; }}
.noUi-handle:focus-visible {{ outline: none; box-shadow: 0 0 0 4px rgba(161,161,170,.4); }}
.bk-slider-value {{ font-family: {MONO}; font-size: 12px; color: {MUTED_FG}; font-weight: 400; }}
/* tabs */
.bk-tabs-header {{ border-bottom: 1px solid {BORDER}; }}
.bk-tab {{
  font-family: {FONT};
  font-size: 13px;
  font-weight: 500;
  color: {MUTED_FG};
  padding: 8px 14px;
  border: none;
  border-bottom: 2px solid transparent;
  background: transparent;
}}
.bk-tab:hover {{ color: {FOREGROUND}; }}
.bk-tab.bk-active {{
  color: {FOREGROUND} !important;
  background: transparent !important;
  border: none !important;
  border-bottom: 2px solid {PRIMARY} !important;
}}
/* accordion (Panel renders each item as a Card) */
:host(.accordion), :host(.card), .accordion, .card {{
  border: none !important;
  box-shadow: none !important;
  background: transparent !important;
  outline: none !important;
}}
:host(.accordion) .card-header-row, .card-header-row {{
  border: none !important;
  background: transparent !important;
}}
.card-title, .card-header-row h3, .card-header h3, .card-title-heading {{
  font-family: {FONT} !important;
  font-size: 12px !important;
  font-weight: 500 !important;
  color: {MUTED_FG} !important;
  margin: 0 !important;
}}
.accordion-header {{
  font-family: {FONT};
  font-size: 12px;
  font-weight: 500;
  color: {MUTED_FG};
  background: transparent !important;
  border: none !important;
  box-shadow: none !important;
  padding: 2px 0 !important;
  display: flex;
  align-items: center;
  gap: 4px;
  cursor: pointer;
}}
.accordion-header:not(:focus-visible) {{ outline: none !important; }}
.accordion-header:hover {{ color: {FOREGROUND}; background: transparent !important; }}
.accordion-header:focus-visible {{ outline: 2px solid {RING}; outline-offset: 2px; border-radius: 4px; }}
/* multichoice */
.choices__inner {{ border-radius: 6px; border-color: {BORDER}; font-size: 13px; background: {CARD}; }}
.choices__list--multiple .choices__item {{
  background: {MUTED}; border: 1px solid {BORDER}; color: {FOREGROUND};
  border-radius: 999px; font-size: 12px;
}}
"""

CARD_CSS = f"""
:host(.cs-card) {{
  background: {CARD};
  border: 1px solid {BORDER};
  border-radius: 12px;
  box-shadow: 0 1px 2px rgba(0,0,0,.05);
  padding: 18px 20px 14px 20px;
  box-sizing: border-box;
}}
:host(.cs-card-flat) {{
  background: transparent;
  border: none;
  box-shadow: none;
  padding: 0;
}}
.cs-title {{
  font-family: {FONT};
  font-size: 15px;
  font-weight: 600;
  letter-spacing: -0.01em;
  color: {FOREGROUND};
  margin: 0;
}}
.cs-desc {{
  font-family: {FONT};
  font-size: 13px;
  color: {MUTED_FG};
  margin: 4px 0 0 0;
  line-height: 1.45;
}}
"""

BANNER_CSS = f"""
.cs-alert {{
  display: flex; gap: 12px; align-items: flex-start;
  font-family: {FONT}; font-size: 13px; line-height: 1.5;
  color: {FOREGROUND};
  background: {CARD};
  border: 1px solid {BORDER};
  border-left: 3px solid #d97706;
  border-radius: 8px;
  padding: 12px 14px;
}}
.cs-alert b {{ font-weight: 600; }}
.cs-badge {{
  display: inline-flex; align-items: center;
  font-family: {FONT}; font-size: 11.5px; font-weight: 600;
  padding: 2px 10px; border-radius: 999px;
  border: 1px solid #fcd34d; background: #fffbeb; color: #92400e;
  white-space: nowrap;
}}
.cs-muted {{ font-family: {FONT}; font-size: 12px; color: {MUTED_FG}; }}
.cs-muted b {{ color: {FOREGROUND}; font-weight: 600; }}
"""

TABLE_CSS = f"""
.cs-table {{
  width: 100%;
  border-collapse: collapse;
  font-family: {FONT};
  font-size: 13px;
}}
.cs-table th {{
  text-align: left;
  font-weight: 500;
  color: {MUTED_FG};
  padding: 8px 10px;
  border-bottom: 1px solid {BORDER};
}}
.cs-table td {{
  padding: 9px 10px;
  border-bottom: 1px solid {BORDER};
  font-family: {MONO};
  font-size: 12.5px;
}}
.cs-table td:first-child {{ font-family: {FONT}; font-weight: 500; }}
.cs-table tr:last-child td {{ border-bottom: none; }}
.cs-note {{ font-family: {FONT}; font-size: 12px; color: {MUTED_FG}; line-height: 1.5; margin: 10px 0 0 0; }}
.cs-note b {{ color: {FOREGROUND}; }}
"""

MARKDOWN_CSS = f"""
:host {{ font-family: {FONT}; }}
p, li {{ font-size: 13px; line-height: 1.55; color: {FOREGROUND}; }}
code {{
  font-family: {MONO}; font-size: 12px;
  background: {MUTED}; border-radius: 4px; padding: 1px 5px;
}}
"""


class Shadcn(Native):
    """Panel design that layers the shadcn tokens over the native widgets."""

    modifiers = {Viewable: {"stylesheets": [Inherit, COMPONENT_CSS]}}


def install_global_css() -> None:
    if GLOBAL_CSS not in pn.config.raw_css:
        pn.config.raw_css.append(GLOBAL_CSS)


def apply_mpl_style() -> None:
    """Match matplotlib figures to the card surface."""
    import matplotlib as mpl

    mpl.rcParams.update(
        {
            "figure.facecolor": CARD,
            "axes.facecolor": CARD,
            "savefig.facecolor": CARD,
            "axes.edgecolor": BORDER,
            "axes.linewidth": 1.0,
            "axes.labelcolor": MUTED_FG,
            "axes.titlecolor": FOREGROUND,
            "axes.titleweight": "bold",
            "axes.titlesize": 9.5,
            "axes.labelsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": "#f0f0f2",
            "grid.linewidth": 0.8,
            "xtick.color": MUTED_FG,
            "ytick.color": MUTED_FG,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "text.color": FOREGROUND,
            "font.family": "sans-serif",
            "font.sans-serif": ["Inter", "Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "legend.frameon": False,
            "legend.fontsize": 7.5,
            "figure.titlesize": 9.5,
            "figure.titleweight": "bold",
            "lines.linewidth": 1.6,
            "axes.prop_cycle": mpl.cycler(
                color=["#18181b", "#2563eb", "#dc2626", "#16a34a", "#d97706", "#7c3aed"]
            ),
        }
    )


def card(title: str, *body, description: str | None = None, flex: str = "1 1 400px"):
    """shadcn Card: bordered surface with a title, optional description, body."""
    desc = f"<p class='cs-desc'>{description}</p>" if description else ""
    head = pn.pane.HTML(
        f"<h3 class='cs-title'>{title}</h3>{desc}",
        stylesheets=[CARD_CSS],
        sizing_mode="stretch_width",
        margin=(0, 0, 10, 0),
    )
    return pn.Column(
        head,
        *body,
        css_classes=["cs-card"],
        stylesheets=[CARD_CSS],
        sizing_mode="stretch_width",
        styles={"flex": flex, "min-width": "0"},
        margin=0,
    )


def section(title: str, *body):
    """Sidebar group: a small uppercase-free heading over its controls."""
    head = pn.pane.HTML(
        f"<h3 class='cs-title'>{title}</h3>",
        stylesheets=[CARD_CSS],
        sizing_mode="stretch_width",
        margin=(14, 0, 6, 0),
    )
    return pn.Column(head, *body, sizing_mode="stretch_width", margin=0)
