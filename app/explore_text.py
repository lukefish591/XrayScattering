"""Captions and equations for the Explore tab's stages.

Each stage adds one idea to the previous one. The text is meant to be read
beside a live plot, so it stays short and says what to look at.
Inline symbols are Unicode/HTML (Panel's Markdown pane has no inline math);
display equations are MathJax via pn.pane.LaTeX.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class StageText:
    label: str  # stage-strip button
    title: str
    lead: str  # one paragraph: what you see and what's new
    eq: str  # display equation(s), $$...$$
    look: str  # "try this" hints, markdown bullets


STAGES = {
    "grow": StageText(
        label="1 · Grow a line",
        title="Growing a rough interface",
        lead=(
            "A film is deposited one atom at a time. Atoms land at random (the noise η), "
            "so the surface roughens. In the **Edwards–Wilkinson** (EW) model the surface "
            "also relaxes downhill at a rate set by its curvature, ν∇²h: valleys fill and "
            "bumps flatten. Each line on the left is the surface at a later time, so the "
            "picture already looks like a multilayer. On the right, the width w grows as a "
            "power of time, w ∝ t<sup>β</sup>, until the largest bumps span the whole box."
        ),
        eq=(
            r"$$\frac{\partial h}{\partial t} = \nu\,\nabla^2 h \;-\; \kappa\,\nabla^4 h"
            r"\;+\; \tfrac{\lambda}{2}(\nabla h)^2 \;+\; \eta(x,t)$$"
        ),
        look=(
            "- **Random deposition** (no relaxation): every column is independent, "
            "β = ½, and the width never saturates.\n"
            "- **EW**: β = ¼ in 1D. Raise ν and the line gets smoother and saturates sooner.\n"
            "- **Mullins** (κ∇⁴h, surface diffusion): β = ⅜.\n"
            "- **KPZ** adds growth along the local normal, λ: cusps and rounded columns "
            "appear, β = ⅓."
        ),
    ),
}
