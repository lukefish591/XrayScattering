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
    "spectrum": StageText(
        label="2 · Fourier view",
        title="The same growth, one wavelength at a time",
        lead=(
            "Split the interface into sine waves of wavevector q. In a linear growth "
            "equation each wave grows and relaxes **on its own**: noise feeds every q "
            "equally, and relaxation removes a wave at a rate ω(q) = νq² (EW). Short "
            "waves reach their steady amplitude almost at once; long waves are still "
            "growing. So the power spectrum P(q) is a **power law** q⁻² at high q and a "
            "flat plateau at low q. The corner between them, q* ≈ (νt)<sup>−½</sup>, "
            "moves to longer wavelengths as the film thickens: the lateral correlation "
            "length grows as ξ ∝ t<sup>1/z</sup> with z = 2."
        ),
        eq=(
            r"$$\frac{d h_q}{dt} = -\omega(q)\,h_q + \eta_q,\qquad "
            r"P(q,t)=\frac{D\left(1-e^{-2\omega(q)t}\right)}{2\,\omega(q)}"
            r"\;\xrightarrow{\;t\to\infty\;}\;\frac{D}{2\nu q^{2}}$$"
        ),
        look=(
            "- The dots are the simulated spectrum; the lines are the formula above. "
            "They agree, mode by mode.\n"
            "- **Mullins**: ω = κq⁴, so the steady slope is −4 and z = 4.\n"
            "- **Random deposition**: ω = 0, nothing relaxes, P stays flat and ξ never grows.\n"
            "- This P(q) = D/(2νq²) is the self-correlation spectrum Salditt uses in "
            "Eq. (3). Later stages show that diffuse scattering measures it."
        ),
    ),
}
