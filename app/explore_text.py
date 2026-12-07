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
        label="4 · Scatter a line",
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
    "sheets": StageText(
        label="5 · Bragg sheets",
        title="Scattering from the whole stack: diffuse Bragg sheets",
        lead=(
            "Now let the X-rays see every interface of the stage 3 multilayer. Where "
            "the interfaces copy each other, their diffuse waves add in phase at "
            "q<sub>z</sub> = 2πn/d, the same condition as the specular Bragg peaks. The "
            "diffuse intensity collects into horizontal **Bragg sheets**. A sheet is "
            "only as sharp as the stack is coherent vertically, so its width in "
            "q<sub>z</sub> is about 2/ξ<sub>⊥</sub>(q<sub>x</sub>). As q<sub>x</sub> grows, ξ<sub>⊥</sub> "
            "shrinks, the sheets broaden and finally vanish (Salditt Fig. 4). "
            "Measuring the width against q<sub>x</sub> on a log plot reads off z (Fig. 6)."
        ),
        eq=(
            r"$$S(\mathbf q)\propto\frac{1}{q_z^{2}}\sum_{i,j}\Delta\rho_i\Delta\rho_j\,"
            r"e^{-iq_z(z_i-z_j)}\,P(q_x)\,e^{-|z_i-z_j|/\xi_\perp(q_x)},\qquad "
            r"\mathrm{FWHM}(q_x)\approx w_0+\frac{2}{\xi_\perp}\propto q_x^{\,z}$$"
        ),
        look=(
            "- **One sample** is a single simulated stack: speckly, like real data. "
            "**Ensemble average** is Eq. (2) with the stack's own ξ<sub>⊥</sub>(q), the "
            "smooth curve the paper fits.\n"
            "- Grey dots on the width plot come from the speckly map; the line is "
            "fitted to the ensemble widths. A floor w₀ from absorption and the finite "
            "stack sets the narrowest sheet.\n"
            "- **Thermalized**: sheets stay sharp to much higher q<sub>x</sub> "
            "(conformal roughness), and the width grows more slowly (z ≈ 1.37).\n"
            "- **Zone integral**: integrate over one Brillouin zone 2π/d. The cross "
            "terms cancel and what is left follows the interfaces' own spectrum "
            "(the paper's Sec. V integration method)."
        ),
    ),
    "surface": StageText(
        label="6 · Surfaces",
        title="Real interfaces are 2D, and that makes EW logarithmic",
        lead=(
            "Everything so far lived in a 2D slice (x, z). A real interface is a "
            "surface h(x, y). The growth law does not change, and each mode still "
            "settles to P = D/(2νq²). But integrating q⁻² over a **2D** q-plane gives a "
            "logarithm, not a power: the height difference grows as g(r) ∝ ln r, the "
            "borderline case H = 0. Diffuse scattering turns that logarithm into a "
            "power law whose exponent depends on q<sub>z</sub>: S(q<sub>∥</sub>) ∝ "
            "q<sub>∥</sub><sup>−(2 − q<sub>z</sub>²B)</sup>, with B the slope of the log. "
            "A self-affine surface instead gives q<sub>∥</sub><sup>−(2+2H)</sup>, always "
            "steeper than 2. Salditt measured γ = 1.56–2.1 for samples A, B, D and E. "
            "Only the logarithm can do that."
        ),
        eq=(
            r"$$C(r)=A-B\ln r\;\Rightarrow\;S(q_\parallel)\propto\frac{1}{q_z^{2}}\int d^2r\,"
            r"\big(e^{q_z^2C(r)}-1\big)e^{i\mathbf q_\parallel\cdot\mathbf r}\propto "
            r"q_\parallel^{-(2-q_z^{2}B)},\qquad C(r)=\sigma^2e^{-(r/\xi)^{2H}}\Rightarrow q_\parallel^{-(2+2H)}$$"
        ),
        look=(
            "- Left: g(r) on a log-r axis. For EW it is a straight line, i.e. ln r. "
            "Switch to self-affine and it bends upward as r<sup>2H</sup>.\n"
            "- Raise q<sub>z</sub>: the EW exponent drops below 2 (paper Sec. V, Figs. 8–9). "
            "Self-affine stays at 2 + 2H until q<sub>z</sub>σ ≳ 1.\n"
            "- **γ map**: the paper's four low-pressure samples sit on the log line "
            "γ = 2 − q<sub>z</sub>²σ²/2 (Salditt's B = σ²/2). Sample C, sputtered above the "
            "thermalization pressure, needs H = 0.7.\n"
            "- The longitudinal scans of Fig. 2 follow too: I ∝ q<sub>z</sub>⁻¹ P(q<sub>z</sub>ω) "
            "gives q<sub>z</sub>⁻³ for the log and q<sub>z</sub><sup>−4.4</sup> for H = 0.7 "
            "(paper: −2.5…−3 and −4…−4.5)."
        ),
    ),
    "salditt": StageText(
        label="7 · W/Si samples",
        title="Salditt's W/Si multilayers, assembled from the pieces",
        lead=(
            "Everything is now in place to read the paper's log plots. Each sample is "
            "60 W/Si bilayers with the thicknesses, densities and roughness of "
            "Table II. The interfaces copy each other with the paper's "
            "ξ<sub>⊥</sub>(q): Edwards–Wilkinson for the low-pressure samples A, B, D, E, "
            "and the steep q<sup>−1.37</sup> law for C. The numpy model on this page "
            "uses only what earlier stages built: Parratt for the specular curve, Eq. (2) "
            "for the diffuse map. Beside it is a full **BornAgain** DWBA calculation of "
            "the same stack (precomputed). DWBA adds refraction, Yoneda wings and "
            "dynamical cusps, which the Born picture leaves out."
        ),
        eq=(
            r"$$R(q_z):\;\text{Bragg peaks at }q_z\approx\sqrt{(2\pi n/d)^2+q_c^2},\;"
            r"\text{envelope}\propto q_z^{-4}e^{-q_z^2\sigma^2}\qquad "
            r"I_{\rm diff}:\;\text{sheets of width }2/\xi_\perp(q_\parallel)\propto q_\parallel^{\,z},\;"
            r"\text{decay}\propto q_\parallel^{-\gamma}$$"
        ),
        look=(
            "- **Specular**: numpy Parratt and BornAgain agree. Compare the first Bragg "
            "peak with the paper's 84/82/40/70/85 %.\n"
            "- **Off-specular**: in the plane of incidence q<sub>x</sub> only reaches a few "
            "10⁻³ Å⁻¹ (stage 4), so the sheets look sharp here. Salditt went out of "
            "the plane for q<sub>∥</sub> up to 1 Å⁻¹.\n"
            "- **Power laws**: every exponent from the earlier stages, for each sample, "
            "beside the paper. The low-pressure samples are EW with log roughness; C is "
            "different on every count."
        ),
    ),
    "detector": StageText(
        label="8 · Detector to q",
        title="From detector pixels to q: why the map is not a rectangle",
        lead=(
            "An area detector records angles, not q. Pixel (column, row) sits at a point "
            "(L, Δx, Δy) from the sample. That direction, seen from a surface tilted by "
            "α<sub>i</sub>, gives the exit angle α<sub>f</sub> above the surface and the "
            "in-plane angle 2θ<sub>f</sub>, and only then q. "
            "q<sub>z</sub> depends on α<sub>f</sub> alone, but on a flat detector "
            "α<sub>f</sub> depends on the row *and* the column, because the in-plane "
            "distance √(L² + Δx²) grows away from the beam column. q<sub>x</sub> depends "
            "on both angles. So detector rows are only roughly lines of constant "
            "q<sub>z</sub>, and columns only roughly lines of constant q<sub>∥</sub>. "
            "The left plot draws the q contours on the detector. The right plot draws the "
            "detector's rows and columns in (q<sub>∥</sub>, q<sub>z</sub>). "
            "The frame is a **toy**, laid out like the CuMn image: beam at column 40, "
            "row 605, specular at row 450. Enter your energy, distance and α<sub>i</sub>."
        ),
        eq=(
            r"$$q_x = k(\cos\alpha_f\cos2\theta_f-\cos\alpha_i),\quad "
            r"q_y = k\cos\alpha_f\sin2\theta_f,\quad "
            r"q_z = k(\sin\alpha_f+\sin\alpha_i),\quad "
            r"q_\parallel=\sqrt{q_x^2+q_y^2}$$"
            r"$$\sin\alpha_f = \hat u_z,\;\tan2\theta_f=\hat u_y/\hat u_x,\;"
            r"\hat u = R_y(-\alpha_i)\,\frac{(L,\;\Delta x,\;\Delta y)}{\sqrt{L^2+\Delta x^2+\Delta y^2}}$$"
        ),
        look=(
            "- **q<sub>z</sub> contours bend**: the same row reaches a lower α<sub>f</sub> "
            "far from the beam column, so q<sub>z</sub> falls slightly along a row. The status "
            "line gives the spread across the top row.\n"
            "- **q<sub>x</sub> ≠ 0 everywhere off the specular**: it grows as "
            "−k(α<sub>f</sub>² − α<sub>i</sub>² + 2θ<sub>f</sub>²)/2. q<sub>∥</sub> is "
            "mostly q<sub>y</sub>, except near the beam column.\n"
            "- **Raise α<sub>i</sub>**: the whole grid slides up in q<sub>z</sub>. The specular, "
            "horizon and Yoneda rows move on the detector; the direct beam doesn't.\n"
            "- **Shorten L or lower the energy** to widen the q range per pixel, and watch the "
            "grid in the right plot shear and curve more.\n"
            "- **Check your distance**: the status line gives the L implied by the specular row."
        ),
    ),
}
