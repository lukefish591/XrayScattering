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
    "stack": StageText(
        label="3 · Stack layers",
        title="Growing a multilayer: how much does each interface copy the one below?",
        lead=(
            "Now deposit Si, then W, then Si again, sixty times over, exactly as in "
            "Salditt's sputter chamber. Every buried interface is simply the growth "
            "front at an earlier time. A bump in one interface is still there after "
            "the next layer, but it has relaxed by a factor e<sup>−νq²Δt</sup>: short "
            "wavelengths are forgotten quickly and long ones are copied upward "
            "(**conformal** roughness). That defines a vertical correlation length "
            "for each wavelength, ξ<sub>⊥</sub>(q) = 1/(νq²), a power law with exponent "
            "z = 2. This is Eq. (3) of the paper and the curves in its Fig. 7."
        ),
        eq=(
            r"$$\langle h_i(q)\,h_j^*(q)\rangle \propto P(q)\,e^{-\nu q^{2}|z_i-z_j|}"
            r"\quad\Rightarrow\quad \xi_\perp(q)=\frac{1}{\nu q^{2}}\propto q^{-z}$$"
        ),
        look=(
            "- **Sample A** has ν<sub>W</sub> = 0: all smoothing happens while Si grows "
            "(the paper's Fig. 5b result), so the W tops are rougher at short scales.\n"
            "- Increase ν and the stack decorrelates faster: ξ<sub>⊥</sub> drops.\n"
            "- **Thermalized (sample C-like)**: at high Ar pressure the adatoms lose "
            "their energy and the smoothing term vanishes. A KPZ nonlinearity takes "
            "over, columns form (compare the TEM in Fig. 3c) and z falls below 2 "
            "(paper: 1.37, KPZ in 1D: 3/2)."
        ),
    ),
    "line": StageText(
        label="4 · Scatter from a line",
        title="Shine X-rays on one rough interface",
        lead=(
            "Take the grown line and send a plane wave at it. In the Born "
            "approximation each piece of the interface scatters with a phase "
            "q·r, and the detector adds them up: the amplitude is a Fourier transform "
            "of e<sup>iq<sub>z</sub>h(x)</sup>. Averaging over many samples splits the "
            "intensity in two. The **specular** part is the beam reflected as if by a "
            "flat mirror, at q<sub>x</sub> = 0. It falls as q<sub>z</sub>⁻⁴ (a sharp step "
            "in density) times the Debye–Waller factor e<sup>−q<sub>z</sub>²σ²</sup>. "
            "The **diffuse** part spreads out in q<sub>x</sub>, and for small "
            "q<sub>z</sub>σ it is just the roughness spectrum P(q<sub>x</sub>) from stage 2."
        ),
        eq=(
            r"$$I(q_x,q_z)\propto\frac{1}{q_z^{2}}\Big|\int dx\,"
            r"e^{iq_z h(x)}e^{-iq_x x}\Big|^{2},\qquad "
            r"R\simeq\Big(\frac{q_c}{2q_z}\Big)^{4}e^{-q_z^{2}\sigma^{2}},\qquad "
            r"I_{\rm diff}\simeq e^{-q_z^{2}\sigma^{2}}\,P(q_x)$$"
        ),
        look=(
            "- **Specular**: the dots (from the simulated line) follow q<sub>z</sub>⁻⁴ until "
            "q<sub>z</sub>σ ~ 1, then drop. This is the decay of Salditt's Fig. 1.\n"
            "- Tick **refraction**: below q<sub>c</sub> the Born result blows up while the "
            "exact (Parratt) curve flattens to total reflection, R = 1.\n"
            "- **Transverse cut**: the diffuse intensity traces P(q<sub>x</sub>) ∝ q<sub>x</sub>⁻²; "
            "raise q<sub>z</sub> and it departs from the PSD as q<sub>z</sub>σ grows.\n"
            "- The dashed curves on the map show the in-plane reach, "
            "|q<sub>x</sub>| < q<sub>z</sub>²/2k. Salditt rotated the detector out of the "
            "plane to reach q<sub>∥</sub> up to 1 Å⁻¹."
        ),
    ),
}
