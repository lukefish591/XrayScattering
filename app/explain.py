"""Static blurbs and MathJax deep dives for the live toy.

Content is built once. Changing sliders must not rebuild these panes.
Equations use pn.pane.LaTeX with renderer='mathjax'. Display: $$...$$.
Inline: \\( ... \\). Grounded in docs/maths ch. 2–8 and the app's actual toys.
"""

from __future__ import annotations

from dataclasses import dataclass

import panel as pn

ACCORDION_CSS = """
.bk-Accordion {
  margin-top: 0 !important;
}
.accordion, .card {
  border: none !important;
  box-shadow: none !important;
  background: transparent !important;
}
.accordion-header, .bk-Accordion .bk-card-header {
  padding: 2px 0 !important;
  font-size: 12px !important;
  font-weight: 500 !important;
  color: #71717a !important;
  background: transparent !important;
  border: none !important;
}
.accordion-header:hover { color: #09090b !important; }
.card-header-row, .card-title { font-size: 12px !important; font-weight: 500 !important; }
.explain-blurb {
  font-size: 12px;
  color: #71717a;
  line-height: 1.5;
  margin: 2px 0 2px 0;
}
.explain-sec {
  font-size: 13px;
  line-height: 1.5;
  margin: 0.4em 0 0.2em 0;
}
"""


@dataclass(frozen=True)
class Item:
    title: str
    blurb: str
    what: str
    eq: str
    inline: str
    scattering: str
    slider: str
    limits: str


def _md(text: str) -> pn.pane.Markdown:
    return pn.pane.Markdown(
        text,
        disable_math=True,
        sizing_mode="stretch_width",
        styles={"font-size": "13px"},
    )


def _tex(src: str) -> pn.pane.LaTeX:
    return pn.pane.LaTeX(
        src,
        renderer="mathjax",
        sizing_mode="stretch_width",
        styles={"font-size": "15px"},
    )


def deep_pane(item: Item) -> pn.Column:
    return pn.Column(
        _md(f"**What it is.** {item.what}"),
        _md("**Defining equation**"),
        _tex(item.eq),
        _tex(item.inline),
        _md(f"**In the scattering formula.** {item.scattering}"),
        _md(f"**When you move the control.** {item.slider}"),
        _md(f"**Limits in this toy.** {item.limits}"),
        sizing_mode="stretch_width",
        margin=(4, 8, 8, 8),
    )


def explain_block(key: str) -> pn.Column:
    item = ITEMS[key]
    acc = pn.Accordion(
        (item.title, deep_pane(item)),
        toggle=True,
        active=[],
        sizing_mode="stretch_width",
        stylesheets=[ACCORDION_CSS],
    )
    blurb = pn.pane.HTML(
        f"<p class='explain-blurb'>{item.blurb}</p>",
        sizing_mode="stretch_width",
        margin=(2, 0, 0, 0),
        stylesheets=[ACCORDION_CSS],
    )
    return pn.Column(
        blurb,
        acc,
        margin=(0, 0, 8, 0),
        sizing_mode="stretch_width",
        css_classes=["explain-ui"],
        name=f"explain-{key}",
    )


def with_explain(widget, key: str, sink: list | None = None) -> pn.Column:
    block = explain_block(key)
    if sink is not None:
        sink.append(block)
    return pn.Column(widget, block, sizing_mode="stretch_width")


ITEMS: dict[str, Item] = {
    "family": Item(
        title="More about C(R) family",
        blurb="Which isotropic correlation shape the random field is built from. Self-affine is PRB (2.25); Gaussian is that family at h=1; capillary is a log g(R) then rescaled to your σ.",
        what="A stationary isotropic random field is specified by one function C(R)=⟨z(R)z(0)⟩, not by a photograph of z. Chapter 4. Three families are offered; islands are an extra two-level layer, not a fourth C(R).",
        eq=r"$$C_{\mathrm{sa}}(R)=\sigma^{2}\exp\bigl[-(R/\xi)^{2h}\bigr]$$",
        inline=r"Gaussian is that formula with \(h=1\). Capillary starts from a log \(g(R)\) (ch. 6) and is then scaled so \(C(0)=\sigma^{2}\).",
        scattering="Born S_diff (ch. 5, PRB (2.28b)) is the Hankel transform of e^{q_z² C}−1. Changing family changes that kernel, hence the rocking line shape. Specular Debye–Waller only sees σ, not the family, if a cutoff exists.",
        slider="Self-affine: h and ξ both matter. Gaussian: the h slider is ignored (forced to 1). Capillary: ξ/h are unused; IR cutoff ξ_ir=80 Å and B=8 are internal defaults, then C is scaled to the σ slider.",
        limits="Not a materials library. Capillary here is not a measured liquid (no k_B T/γ). PRB Sec. II.D log g without IR cutoff has no δ-function specular; this toy always scales C(0) to σ² so a cutoff is implied.",
    ),
    "sigma": Item(
        title="More about σ",
        blurb="Root-mean-square height of the zero-mean surface. Sets C(0)=σ² and the Debye–Waller factor e^{−q_z² σ²}.",
        what="σ = √⟨z²⟩ after subtracting the mean plane (ch. 3). It is a vertical scale, not a lateral one. PRB Sec. V quotes σ=7.6 Å for their Pyrex — illustration, not your sample.",
        eq=r"$$C(0)=\sigma^{2},\qquad S_{\mathrm{spec}}\propto e^{-q_z^{2}\sigma^{2}}/q_z^{2}$$",
        inline=r"The characteristic function of a Gaussian height difference is \(\langle e^{-iq_z X}\rangle=e^{-q_z^{2}g/2}\) with \(g(0)=0\) and \(g(\infty)=2\sigma^{2}\) if C dies (ch. 3, 5).",
        scattering="Larger σ kills specular faster as q_z grows and, through e^{q_z² C}−1, fattens diffuse. At small q_z σ the diffuse kernel linearises to C itself (PRB (4.43)).",
        slider="The heatmap colour range grows; C(R) at R=0 jumps as σ²; g(R) saturates near 2σ²; specular drops faster; rocking overall scale is normalised in the toy so look at shape and at the fit table.",
        limits="The generator rescales the FFT field to this σ after drawing, so the map always matches the slider even on a small grid. Islands add extra height contrast on top, then the map is re-centred (mean removed) but not re-forced to σ.",
    ),
    "xi": Item(
        title="More about ξ",
        blurb="Lateral cutoff of C(R): beyond ξ, heights forget each other. Sets the width of the diffuse peak in q∥ ~ 2π/ξ.",
        what="PRB (2.9)/(2.25) introduced ξ so that an ideal self-affine g(R)∝R^{2h} (which diverges) saturates. Physically: the hill size above which the surface looks like a finite-amplitude field, not an unbounded walk.",
        eq=r"$$C(R)=\sigma^{2}\exp\bigl[-(R/\xi)^{2h}\bigr]$$",
        inline=r"Large islands in real space are narrow features in \(q_\parallel\) (ch. 2 scaling / uncertainty).",
        scattering="S_diff(q∥) is the Hankel transform of e^{q_z² C(R)}−1. Stretching ξ squeezes that transform toward q∥=0: a sharper near-specular ridge.",
        slider="Heatmap features get broader. C(R) decays more slowly. PSD piles up at small q. The rocking curve peaks more tightly around q_x=0. Fit ξ is only trustworthy between a few dx and ~L/3.",
        limits="Unused for the capillary family (IR cutoff is internal). Coherence ξ_coh is a different length: it multiplies C by e^{−R/ξ_coh} in the detector model only, not on the true map.",
    ),
    "h": Item(
        title="More about Hurst h",
        blurb="Roughness exponent: small h is jagged (high-q PSD), h→1 is rolling hills. Surface fractal dimension D_s=3−h (PRB (2.8)).",
        what="Self-affine, not self-similar: z scales differently from x,y (ch. 5.3). Also called α in some roughness literature. PRB Pyrex illustration used h=0.2.",
        eq=r"$$g(R)=2\sigma^{2}\bigl(1-e^{-(R/\xi)^{2h}}\bigr),\qquad D_s=3-h$$",
        inline=r"At large \(q_z\) and no cutoff, PRB (2.22) has \(S(q_\parallel=0)\propto q_z^{-2-2/h}\); this toy always has a cutoff.",
        scattering="h tilts the short-R cusp of C, hence the high-q∥ tail of S_diff. Specular (only σ) does not see h.",
        slider="Lower h: heatmap looks noisier at small scales; C(R) drops faster just off R=0; PSD is flatter at large q. Gaussian family ignores this slider (h=1).",
        limits="Fit h is weakly constrained on a short rocking cut, especially with resolution blur. Bounds in the fitter are 0.15–0.95.",
    ),
    "N": Item(
        title="More about N (grid)",
        blurb="Number of samples along x and y. Pixel size dx=L/N. Larger N is slower and only needed when ξ is not many pixels.",
        what="The FFT generator (ch. 3–4) draws one period-L torus of N×N heights. That is a realisation of the random field, not the ensemble.",
        eq=r"$$\Delta x=L/N,\qquad q_{\max}\sim\pi/\Delta x$$",
        inline=r"Nyquist: features smaller than \(\sim 2\Delta x\) cannot live on the grid.",
        scattering="N does not enter S_diff, which is computed from the analytic C(R), not from the pixel map. N does affect the empirical C from the heatmap and the rebuilt map.",
        slider="Bigger N: finer heatmap, empirical C closer to theory, slower updates. Default 96 is the performance target (well under a second).",
        limits="The surface is periodic. N runs up to 8192 (≤96 in the browser build), but cost grows as N²: about 2 s at N=1024 and roughly 40 s and 3 GB per update at N=5000 (about 8 GB at N=8192, which swaps on an 8 GB machine), once measurement and fit run too.",
    ),
    "L": Item(
        title="More about L (box)",
        blurb="Physical side length of the map (Å). Together with N it sets dx. ξ should sit comfortably inside L.",
        what="One periodic patch of area L². Ergodicity (ch. 3): averaging over this patch stands in for the ensemble ⟨z(0)z(R)⟩.",
        eq=r"$$C(\mathbf{R})\approx\frac{1}{A}\int_A d^{2}R'\,z(\mathbf{R}')z(\mathbf{R}'+\mathbf{R})$$",
        inline=r"If \(\xi\gtrsim L/3\), that integral never sees C decay, and a fit cannot recover \(\xi\).",
        scattering="Born integrals use R_max=max(6ξ, 0.45 L) with a cosine taper — a numerical cutoff, not an extra physical ξ.",
        slider="Larger L at fixed N coarsens dx (loses high-q). Larger L at fixed dx needs larger N (not automatic here).",
        limits="Not a beam footprint. Footprint is a separate 1/sinα intensity weight on the detector curve.",
    ),
    "seed": Item(
        title="More about seed / re-roll",
        blurb="RNG seed for the Gaussian field (and islands). Same seed ⇒ identical map. Re-roll adds 1. Scattering of a Gaussian field should barely care which realisation you drew.",
        what="A random field has many realisations sharing C(R) (ch. 3). Intensity formulas use ⟨e^{−iq_z X}⟩, an ensemble object. One map is for looking; S_diff in this app is computed from the analytic C, not from that one map.",
        eq=r"$$z=\mathcal{F}^{-1}\!\bigl[\tilde\eta(\mathbf{q})\,\sqrt{P(\mathbf{q})}\bigr]$$",
        inline=r"Here \(\tilde\eta\) is white Gaussian noise; \(P\) is the FFT of \(C\) (Wiener–Khinchin, ch. 4). The field is then rescaled to \(\sigma\).",
        scattering="Changing seed changes the heatmap and empirical C (sampling noise) and the rebuilt map (different draw). The detector curve, being from analytic C, stays put unless islands are on (islands are placed with the same seed).",
        slider="Re-roll: watch the heatmap rearrange while C(R) theory overlay stays put. With islands, disk centres jump and the detector can move a little via the changed height field only through σ-like contrast — actually the detector still uses analytic C of the continuous family, not the island layer. So seed mainly teaches that one picture ≠ the statistic.",
        limits="The rebuilt map uses seed+3, on purpose, so it cannot coincide with the left map even if C matched perfectly.",
    ),
    "islands": Item(
        title="More about islands/pits",
        blurb="Optional two-level disks of height Δ on the Gaussian field. The heightmap engine scatters from them directly; the analytic engine cannot (it assumes Gaussian heights).",
        what="Islands are not a Gaussian height-difference process (Physica A 1996). The phase-screen intensity |F|² needs no Gaussian assumption, so it captures form factor × structure factor automatically.",
        eq=r"$$R(q_z)=R_F\bigl[1-4\phi(1-\phi)\sin^{2}(q_z\Delta/2)\bigr]$$",
        inline=r"Check: the specular dip at \(q_z\Delta=\pi\) is reproduced by the heightmap engine through \(\lvert\langle e^{-iq_z z}\rangle\rvert^{2}\).",
        scattering="With islands on, the Gaussian fit is no longer the right model, so the fit table shows a large χ²/dof and its σ, ξ, h are effective values, not Δ, φ or the disk radius.",
        slider="Tick the box and look at the specular scan: oscillations with period 2π/Δ appear. Diffuse peaks where the specular dips.",
        limits="Random disks with minimum spacing, thinned toward φ. No Wu (13) hard-disk S(q) and no Percus–Yevick; the structure factor is whatever the random arrangement gives.",
    ),
    "phi": Item(
        title="More about coverage φ",
        blurb="Target area fraction of disks when islands are on. Specular two-level contrast is largest near φ=1/2 (Physica (11)).",
        what="φ is the probability a random surface point sits on an island (ch. 7.2). Bare fraction is 1−φ.",
        eq=r"$$\bigl\langle e^{-iq_z z}\bigr\rangle=(1-\phi)+\phi\,e^{-iq_z\Delta}$$",
        inline=r"The factor \(4\phi(1-\phi)\) in Physica (11) is a downward parabola peaked at \(\phi=1/2\).",
        scattering="Would modulate specular oscillations if the detector used the two-level formula. In this app it only changes how many disks are kept on the map.",
        slider="Higher φ: more (or larger total) disk area. Placement may miss the target when disks overlap the exclusion zone.",
        limits="Dart-throwing with a coverage trim, not a grand-canonical equilibrium.",
    ),
    "delta": Item(
        title="More about island height Δ",
        blurb="Step height of each disk (Å). Sets the q_z oscillation period 2π/Δ in a true two-level specular (Physica).",
        what="If every island has the same thickness, h_pdf(ζ)=δ(ζ−Δ) and h(q_z)=e^{−iq_z Δ} (Physica (9)). Pits are Δ<0; here Δ is a positive add-on.",
        eq=r"$$\Delta q_z = 2\pi/\Delta$$",
        inline=r"Kiessig-like fringes from a single step: period \(\Delta q_z=2\pi/\Delta\), not a multilayer stack (ch. 7).",
        scattering="Would appear in |⟨e^{−iq_z z}⟩|². Not in the current detector kernel.",
        slider="Taller disks: stronger contrast on the heatmap. Mean is subtracted after adding disks.",
        limits="No size distribution of Δ; one value only.",
    ),
    "island_R": Item(
        title="More about island radius",
        blurb="Disk radius (Å). A disk form factor is 2J_1(q∥ R)/(q∥ R); large R ⇒ narrow peak in q∥ (ch. 2, 7).",
        what="Form factor f(q∥) is the FT of the island shape (Physica (3)). Physica’s fits used a Gaussian average of |f|² rather than a pure disk.",
        eq=r"$$f(q_\parallel)\propto \frac{2J_1(q_\parallel R)}{q_\parallel R}$$",
        inline=r"First zero of \(J_1\) is near \(q_\parallel R\approx 3.83\), so a 36 Å disk has a form-factor node around \(0.11\,\mathrm{\AA}^{-1}\).",
        scattering="Would multiply S_diff. Not applied on the right-hand plots.",
        slider="Bigger R: fatter disks, fewer fit in the box at fixed min-spacing.",
        limits="Hard disks, not Wu’s in-plane correlation g_pair.",
    ),
    "island_d": Item(
        title="More about min spacing d",
        blurb="Exclusion diameter: dart-thrown centres cannot sit closer than d. A cheap stand-in for a hole in S(q) at small q, not Wu (13).",
        what="A liquid-like island gas has S(q)→0 as q→0 if the film cannot compress (coverage conserved) and a peak near 2π/d (ch. 7). This toy only enforces a hard minimum distance.",
        eq=r"$$S(q)\to 0\quad(q\to 0)\quad\text{for conserved coverage (ideal)}$$",
        inline=r"Earlier explorations needed a modest packing fraction to avoid \(S<0\); this live app does not compute \(S(q)\) at all.",
        scattering="Unused in the detector.",
        slider="Larger d: fewer islands, more regular looking gaps.",
        limits="Not a pair-correlation function g_pair(r).",
    ),
    "heatmap": Item(
        title="More about the true heatmap",
        blurb="One realisation of z(x,y). Colour is height in Å. Illustrative — not an AFM of your sample.",
        what="Drawn as an FFT-filtered Gaussian field matching C(R), then optionally disks. The beam, if it averages many patches, does not measure this picture (ch. 3).",
        eq=r"$$P(\mathbf{q}_\parallel)=\int d^{2}R\,C(\mathbf{R})\,e^{-i\mathbf{q}_\parallel\cdot\mathbf{R}}$$",
        inline=r"The map is \(\mathcal{F}^{-1}[\tilde\eta\sqrt{P}]\), rescaled so \(\mathrm{std}(z)=\sigma\).",
        scattering="Used for empirical C(R) on the left. Detector intensity is not |FT(this map)|²; it is the Born kernel of the analytic C.",
        slider="σ, ξ, h, family, seed, islands all rewrite the picture. Measurement sliders do not — the surface is cached.",
        limits="Periodic box. Colour scale autoscale, so a flat-looking image may still have small σ.",
    ),
    "CR": Item(
        title="More about C(R)",
        blurb="Height–height correlation ⟨z(R)z(0)⟩. Solid: theory. Dashed: estimated from the map. C(0)=σ²; C(∞)→0 if a cutoff exists.",
        what="PRB’s C (ch. 4.1). Some communities plot C/σ². This app plots Å², un-normalised, like PRB.",
        eq=r"$$C(\mathbf{R})=\bigl\langle z(\mathbf{R})z(\mathbf{0})\bigr\rangle$$",
        inline=r"The dashed curve is the radial bin of the FFT autocorrelation of the map (ergodic stand-in for \(\langle z(0)z(R)\rangle\), ch. 3.3).",
        scattering="S_diff ∝ Hankel[e^{q_z² C}−1]. At small q_z σ, ≈ Hankel[C] = PSD.",
        slider="σ sets the intercept. ξ sets the decay length. h sets the short-R shape. A ragged dashed line means the box is too small to sample C.",
        limits="Finite-R cosine taper on Hankel integrals (not shown on this plot). Empirical C is biased at large R by the periodic image.",
    ),
    "gR": Item(
        title="More about g(R)",
        blurb="Height-difference function ⟨[z(R)−z(0)]²⟩=2σ²−2C(R). Saturates at 2σ² when points become independent.",
        what="PRB (2.5), also called the structure function (ch. 4.2). Self-affine without cutoff: g∝R^{2h} forever.",
        eq=r"$$g(R)=2\sigma^{2}-2C(R)$$",
        inline=r"The Gaussian average in Born is \(e^{-q_z^{2} g(R)/2}=e^{-q_z^{2}\sigma^{2}}e^{q_z^{2} C(R)}\) (ch. 5.1).",
        scattering="You never measure g directly; you measure its consequence in S_spec and S_diff.",
        slider="Tracks C: if C fails to decay, g fails to saturate — usually ξ too large versus L.",
        limits="Plotted from theory C, not from pairwise heights on the map.",
    ),
    "psd": Item(
        title="More about the PSD",
        blurb="Power spectral density of height: FT of C(R) (Wiener–Khinchin). Not equal to intensity except at small q_z σ.",
        what="P(q∥)=⟨|z̃|²⟩/area (ch. 4.4). Parseval: σ² is the integral of P. Large ξ ⇒ P concentrated at small q.",
        eq=r"$$P(q_\parallel)=2\pi\int_0^{\infty} R\,dR\,C(R)\,J_0(q_\parallel R)$$",
        inline=r"Isotropy turned the 2D FT into a Hankel transform of order 0 (ch. 4.5). Intensity at large \(q_z\sigma\) uses \(e^{q_z^{2}C}-1\), not \(C\).",
        scattering="PRB (4.43): S_diff ∝ P only after linearising e^{q_z² C}−1≈q_z² C.",
        slider="h controls the high-q slope-ish tail; ξ the low-q pile-up. Log y-scale hides nothing but needs P>0 (we clip at 1e−30).",
        limits="Computed from analytic C with a cosine taper, not from |FFT(map)|².",
    ),
    "wavelength": Item(
        title="More about wavelength λ",
        blurb="X-ray wavelength (Å). Cu Kα is 1.54 Å. Sets k=2π/λ and therefore how angles map into q.",
        what="Vacuum wavevector k_0=2π/λ (ch. 8.4). Smaller λ ⇒ larger q at the same angle.",
        eq=r"$$k=2\pi/\lambda,\quad q_z=k(\sin\alpha+\sin\beta),\quad q_x=k(\cos\beta-\cos\alpha)$$",
        inline=r"Rocking at fixed \(2\theta=2\alpha\) (this app) moves \(\alpha\) and \(\beta\) in opposite directions so \(q_z\) stays nearly constant.",
        scattering="Enters only through kinematics, not through C(R). Born S is a function of q, not of λ separately.",
        slider="Shorter λ stretches the q_x axis of a rocking scan (same degree range covers more q). Critical angle also depends on λ via n, but δ,β here are fixed numbers, not scaled with λ².",
        limits="Optical constants δ,β are the PRB-like Pyrex illustration (6.3×10⁻⁶, 8.5×10⁻⁸) and do not track λ. Toy.",
    ),
    "alpha": Item(
        title="More about incidence α",
        blurb="Grazing incidence (degrees). Sets q_z = 2k sinα for the in-plane scan and the fixed α_i of the q-map. Below α_c the beam is evanescent.",
        what="Grazing geometry (review §2, §5.2). Below the critical angle α_c≈√(2δ) there is total external reflection and the wave penetrates only a few nm. |T|² peaks near α_c (Yoneda).",
        eq=r"$$\alpha_c\approx\sqrt{2\delta},\qquad q_z=k(\sin\alpha_i+\sin\alpha_f)$$",
        inline=r"With \(\delta=6.3\times 10^{-6}\), \(\alpha_c\approx 0.20^{\circ}\). The joint fit also uses \(1.5\alpha\) and \(2.25\alpha\).",
        scattering="In-plane scan: α_i=α_f=α. q-map: α_i fixed, rows are α_f. The Born approximation needs k_z σ ≪ 1 and ξ k_z²/k₀ ≪ 1 (review §5.4.6); the status line warns when this fails.",
        slider="Larger α raises q_z, so e^{q_z²C} matters more and σ becomes easier to fit, but you leave the DWBA regime once k_z σ approaches 1.",
        limits="Only the α-dependence of the scattering is modelled; no beam divergence in α.",
    ),
    "scan": Item(
        title="More about scan type",
        blurb="In-plane: q∥ from the in-plane exit angle 2θ_f at α_i=α_f. q-map: α_f vs q∥ at fixed α_i (Yoneda visible). Specular: |R|² vs q_z. Rocking: legacy coplanar scan.",
        what="Only a scan with q∥ reaching ~1/ξ sees ξ and h (review p.285: H comes from the power-law tail at q∥ ≳ 2π/ξ). Specular constrains σ only.",
        eq=r"$$S\propto\frac{e^{-\mathrm{Re}(q_{z1}^{2})\sigma^{2}}}{\lvert q_{z1}\rvert^{2}}\int d^{2}R\,\bigl[e^{\lvert q_{z1}\rvert^{2}C(R)}-1\bigr]e^{-i\mathbf{q}_\parallel\cdot\mathbf{R}}$$",
        inline=r"This is Renaud et al. (2009) Eq. 120. The heightmap engine evaluates the same thing from \(\lvert F\rvert^{2}\) with \(F=\int e^{-iq_{z1}z}e^{-i\mathbf{q}_\parallel\cdot\mathbf{r}}d^{2}r\).",
        scattering="Rocking is kept only to show why it fails: its q∥ never exceeds ~5×10⁻³ Å⁻¹, far below 1/ξ, so it only displays the footprint factor and the beam window. Do not use it to fit ξ or h.",
        slider="Switch to specular: ξ and h become unidentified (no q∥) and only σ is fitted. Switch to q-map to see the Yoneda band at α_f=α_c with DWBA ticked.",
        limits="The box has period L, so q∥ below 2π/L is not resolved (those points are dropped from the fit). Intensities are relative.",
    ),
    "npts": Item(
        title="More about detector points",
        blurb="How many samples along the scan (or √n on a q-map). More points: smoother curves, slightly slower Hankel loop.",
        what="A real detector has pixels; here it is just a sampling of the model I(q).",
        eq=r"$$I_i=I_{\mathrm{model}}(q_i)$$",
        inline=r"q-map side length is \(\max(16,\min(40,\sqrt{n}))\).",
        scattering="Does not change physics, only discretisation and the resolution/pixel rebin grid.",
        slider="Watch compute time in the status line. Fit quality barely needs >81 on the default rocking.",
        limits="Not a real detector solid angle.",
    ),
    "rock": Item(
        title="More about rocking range (legacy)",
        blurb="Half-width in degrees of the coplanar rocking offset. Only used by the legacy rocking scan.",
        what="A rocking scan at fixed 2θ swings α and β oppositely through the specular ridge. In this geometry q_x ≈ k α_off and stays tiny.",
        eq=r"$$q_x=k\bigl(\cos\beta-\cos\alpha\bigr)$$",
        inline=r"At \(\lambda=0.7\,\mathrm{\AA}\), \(\alpha=1.2^{\circ}\) and a \(0.8^{\circ}\) range the largest \(q_x\) is only \(5\times10^{-3}\,\mathrm{\AA}^{-1}\).",
        scattering="That is below 1/ξ for every ξ in the UI (10–120 Å), so the rocking curve does not see the correlation length.",
        slider="Ignored by in-plane, q-map and specular scans.",
        limits="Points with α or β < 0.03° are dropped so we do not hit the horizon.",
    ),
    "dq": Item(
        title="More about resolution Δq",
        blurb="Gaussian FWHM in Å⁻¹ convolved along the scan. A δ-function specular would become this blob (ch. 8.1).",
        what="I_meas=S∗R_res. Never fit S_diff line shapes without stating R_res (ch. 8.1, PRB Sec. V).",
        eq=r"$$I_{\mathrm{meas}}(q)=\int dq'\,S(q')\,R_{\mathrm{res}}(q-q')$$",
        inline=r"FWHM \(\Delta q\) maps to Gaussian \(\sigma=\Delta q/2.355\) in bin units. Convolution theorem: a finite real-space window is this blur in \(q\).",
        scattering="Widens the rocking peak, mimicking a shorter effective ξ. The fitter does not deconvolve, so fitted ξ shrinks as you raise Δq.",
        slider="Set to 0 for a clean theory curve. q-map blurs only along q∥.",
        limits="1D Gaussian, not the actual slit machine. Out-of-plane q_y integration (PRB (2.30)) is omitted.",
    ),
    "xic": Item(
        title="More about coherence length ξ_coh (legacy)",
        blurb="Legacy rocking scan only: multiplies C(R) by e^{−R/ξ_coh}. The heightmap and analytic engines use the box size L as the coherent patch.",
        what="Projected coherence from bandwidth and source size. Distinct from the sample’s ξ. A finite coherent patch also bounds the smallest resolvable q∥.",
        eq=r"$$C_{\mathrm{eff}}(R)=C(R)\,e^{-R/\xi_{\mathrm{coh}}},\qquad \Delta q_{\min}\sim 2\pi/L$$",
        inline=r"In the new engines the periodic box \(L\) plays this role; raise \(L\) to resolve smaller \(q_\parallel\).",
        scattering="Applied to C(R), not to the kernel e^{q_z²C}−1. The difference is ≤3% for q_zσ ≤ 1.6, so this is a minor point.",
        slider="Only moves the legacy rocking curve and sweeps that use it.",
        limits="Exponential window, not the Kummer/Dutta–Sinha form.",
    ),
    "foot": Item(
        title="More about footprint",
        blurb="Illuminated area vs beam size, and spill-over for a finite sample. Diffuse gains min(1/sinα, L_s/H). Specular loses min(1, L_s sinα/H).",
        what="The footprint on the surface is H/sinα for a beam of height H. A large sample intercepts it all; a short one clips it (review Eq. 114–116).",
        eq=r"$$\frac{I_{\mathrm{diff}}}{I_0}\propto\min\!\Bigl(\frac{1}{\sin\alpha_i},\frac{L_s}{H}\Bigr),\qquad R_{\mathrm{spec}}\to R\,\min\!\Bigl(1,\frac{L_s\sin\alpha}{H}\Bigr)$$",
        inline=r"For a large sample the specular curve has no footprint factor at all: the beam area cancels in \(R=\lvert n^{2}-1\rvert^{2}k^{4}e^{-q_z^{2}\sigma^{2}}/q_z^{4}\).",
        scattering="The in-plane scan keeps α_i fixed, so footprint only rescales it. In the joint fit the factor is known and divided out.",
        slider="Shorten the sample (sample length) to see low-α specular points clipped. Untick to see per-unit-area scattering.",
        limits="Beam height is fixed at 50 µm, flat profile, no divergence.",
    ),
    "dwba": Item(
        title="More about DWBA (Yoneda, in-medium q_z)",
        blurb="Distorted-wave Born approximation: diffuse × |t_i t_f|² with the transmitted q_z1 = k_z1(α_i)+k_z1(α_f) inside S (review Eq. 119–120).",
        what="Roughness perturbs the exact smooth-surface waves. Near α_i or α_f = α_c the transmission |t|² reaches 4 (non-absorbing), giving the Yoneda peak. The specular curve always uses Fresnel × Névot–Croce.",
        eq=r"$$t=\frac{2k_{z0}}{k_{z0}+k_{z1}},\quad q_{z1}=k_{z1}^{i}+k_{z1}^{f},\quad k_{z1}=k\sqrt{n^{2}-\cos^{2}\alpha}$$",
        inline=r"The heightmap engine uses complex \(q_{z1}\) directly, which gives \(e^{-\mathrm{Re}(q_{z1}^{2})\sigma^{2}}\) and \(e^{\lvert q_{z1}\rvert^{2}C}\) exactly as in Eq. 120.",
        scattering="q-map: α_f varies, so |t_f|² traces the Yoneda band at α_f=α_c. In-plane scan: α_i=α_f, a constant factor. First-order DWBA does not conserve energy for large ξ k_z²/k₀ (review p.290).",
        slider="Tick it and use the q-map at α_i ≈ 0.3–0.6° to see the band at α_c ≈ 0.20°. Far above α_c, |t|→1 and nothing changes.",
        limits="n=1−δ+iβ with fixed Pyrex-like δ,β. Single-interface, analytic continuation of the field (review p.284); no multilayers.",
    ),
    "noise": Item(
        title="More about noise mix",
        blurb="0 = noiseless model. 1 = Poisson draws at counts_scale=1e5 mixed in. Fit uncertainties explode when the curve is noisy.",
        what="Photon counting is Poisson. Mixed here as (1−m) I + m Poisson(I×scale)/scale so you can morph from theory to counts.",
        eq=r"$$I_{\mathrm{obs}}=(1-m)I + m\,\mathrm{Poisson}(I\cdot S)/S$$",
        inline=r"\(m\) is the slider, \(S=10^{5}\). Seed for noise is the surface seed + 17.",
        scattering="Does not change the expected S; it changes one draw. The fitter treats all points equally (no Poisson weights).",
        slider="At 0 the inversion/fit can recover C reasonably. At large m the table’s 1σ balloons and C_inv rings.",
        limits="Not a full error model (no dead time, no cosmic, no background except the unused background parameter defaulting to 0).",
    ),
    "pix": Item(
        title="More about pixel Δq",
        blurb="Rebins the scan into pixels of this width (Å⁻¹). 0 keeps native samples. A crude detector-pixel model.",
        what="Distinct from resolution FWHM: rebin is averaging into fewer bins, not a Gaussian smear (though both lose information).",
        eq=r"$$I_{\mathrm{pix}}(q_c)=\mathrm{mean}\{I(q):q\in\mathrm{bin}(q_c)\}$$",
        inline=r"Number of bins is \(\max\bigl(8,\mathrm{round}((q_{\max}-q_{\min})/\Delta q_{\mathrm{pix}})\bigr)\).",
        scattering="Coarse pixels hide the rocking peak shape and bias ξ like a poor resolution function.",
        slider="Leave at 0 unless you want to see discretisation. Unused in a useful way on q-map (q-map uses its own grid).",
        limits="Uniform bins in the plotted x, not equal solid angle.",
    ),
    "detector": Item(
        title="More about detector data",
        blurb="Toy counts (arbitrary units, scan normalised to its peak) or reflectivity |R|² for specular. Not measured data. Resolution, pixel binning and noise are applied last.",
        what="A detector records I(q), not z(x,y). Here I(q) is computed from the displayed heightmap (and three more realisations) by a phase-screen FFT, so speckle and finite-size effects are real.",
        eq=r"$$S(\mathbf{q})=\frac{\langle\lvert F-\langle F\rangle\rvert^{2}\rangle}{A\,\lvert q_{z1}\rvert^{2}},\quad F=\int e^{-iq_{z1}z(\mathbf{r})}e^{-i\mathbf{q}_\parallel\cdot\mathbf{r}}d^{2}r$$",
        inline=r"Averaged over a Gaussian ensemble this equals the Born kernel \(e^{-q_z^{2}\sigma^{2}}\int(e^{q_z^{2}C}-1)\ldots\); agreement is tested to a few percent at \(L=768\) Å.",
        scattering="Ring-averaged over |q∥|, so one realisation still looks smooth. Fewer realisations means more speckle noise at small q∥.",
        slider="Every right-hand control, plus the surface σ, ξ, h, family, N, L, seed and islands. Changing only measurement knobs reuses the cached realisations.",
        limits="No beam divergence ellipsoid, no sample curvature. Absolute scale is arbitrary.",
    ),
    "fit_table": Item(
        title="More about the fit vs true table",
        blurb="Joint least-squares of (A, σ, ξ, h) to three in-plane scans at α, 1.5α and 2.25α, in log-intensity, with the optics (|t|², q_z1, footprint) divided out.",
        what="σ lives in the absolute scale and in how the scan changes with q_z, so one normalised line cannot fix it (review p.285: two or more out-of-plane angles). ξ and h come from the shape and the power-law tail.",
        eq=r"$$\min_{A,\sigma,\xi,h}\ \sum_{\mathrm{scans}}\sum_{q_\parallel}\Bigl[\frac{\ln I-\ln A-\ln S(q_\parallel;\sigma,\xi,h)}{\varepsilon}\Bigr]^{2}$$",
        inline=r"The relative error \(\varepsilon\) is 3% plus shot noise. The 1σ is from the Jacobian, inflated by \(\sqrt{\chi^{2}/\mathrm{dof}}\) when \(\chi^{2}/\mathrm{dof}>1\).",
        scattering="A large χ²/dof means the model misses the data: resolution blur, islands, or a capillary surface fitted as self-affine. Errors are then a lower bound, not the true bias.",
        slider="Add noise: the errors grow honestly. Switch to specular: only σ is returned. Tick islands: χ²/dof jumps.",
        limits="Bounds σ∈[0.3,30], ξ∈[5, 0.4L], h∈[0.15,0.95]. Parameters at a bound are flagged. q∥ below 2π/L is excluded.",
    ),
    "fit_curves": Item(
        title="More about rebuilt C(R) / PSD",
        blurb="Black: true C and P. Red: self-affine C from the fitted (σ,ξ,h). Dotted: Hankel inversion of S_diff for C (needs a σ). Shapes only.",
        what="Forward: C→S_diff. Inverse: (i) parametric fit; (ii) invert the Hankel of (e^{q_z² C}−1) given σ (ch. 5, 4.5).",
        eq=r"$$e^{q_z^{2}C(R)}-1=\mathcal{H}^{-1}\!\bigl[q_z^{2} e^{q_z^{2}\sigma^{2}}S_{\mathrm{diff}}\bigr]$$",
        inline=r"Then \(C=\ln(1+f)/q_z^{2}\). That inversion assumes the Born kernel, no DWBA wings, no resolution, and a known \(\sigma\).",
        scattering="PSD panels are Hankel[C_true] vs Hankel[C_fit], not |I(q)|. Do not read the red PSD as ‘the measurement’.",
        slider="On a clean rocking scan, red overlaps black. Resolution, noise, ξ_coh, DWBA, or capillary family peel them apart. Dotted C_inv rings near R=0 from finite-q truncation.",
        limits="Tapered Hankel; C_inv is clipped to ±5σ². Specular uses auxiliary rocking for both the fit and this inversion.",
    ),
    "rebuild": Item(
        title="More about the rebuilt map",
        blurb="NOT the original. A new random-phase FFT field whose C(R) is the fitted one. Scattering measures intensity (no phase of z̃).",
        what="Wiener–Khinchin gives P=FT[C], which is |z̃|² in expectation, not arg(z̃). Drawing a new phase is the same algorithm as the true map, different seed (ch. 3–4).",
        eq=r"$$z_{\mathrm{reb}}=\mathcal{F}^{-1}\!\bigl[e^{i\theta_{\mathrm{new}}}\sqrt{P_{\mathrm{fit}}}\bigr]$$",
        inline=r"\(\theta_{\mathrm{new}}\) is not the true phase. There is no unique \(z(x,y)\) compatible with \(S_{\mathrm{diff}}\).",
        scattering="This is pedagogy, not phase retrieval (CDI/ptychography would need coherent oversampling and a different inverse).",
        slider="It should look statistically like the left map (same blob size) but the hills are elsewhere. If the fit is bad, the blob size is wrong too.",
        limits="Uses fitted self-affine C even when the truth was capillary or had islands. Seed is original+3 so it cannot accidentally match.",
    ),
    "profile1d": Item(
        title="More about the 1D profile",
        blurb="A height profile z(x), uniform in y, drawn from the same C(x) families as the 2D surface. Dashed: C from the profile itself.",
        what="A 1D surface is a stationary random line with C(x)=⟨z(x)z(0)⟩ depending only on |x|. The FFT filter makes a line whose power spectrum is the transform of C.",
        eq=r"$$z(x)=\mathcal{F}^{-1}\!\bigl[\sqrt{P(q)}\,\tilde\eta(q)\bigr],\qquad P(q)=\int dx\,e^{-iqx}C(x)$$",
        inline=r"\(\tilde\eta\) is unit white noise. The draw is rescaled so \(\langle z^{2}\rangle=C(0)=\sigma^{2}\).",
        scattering="Only C(x) enters the diffuse kernel below. The particular draw (seed) does not.",
        slider="N and L set the spacing dx=L/N. ξ and h set the correlation length and roughness. Changing the seed redraws the profile.",
        limits="One lateral direction only: no 2D sheet, no islands. The profile is periodic in L, so keep L well above ξ.",
    ),
    "sdiff1d": Item(
        title="More about the 1D diffuse scan",
        blurb="Born diffuse scattering along q_x at fixed q_z. A cosine transform replaces the 2D Hankel transform.",
        what="A 1D surface has no q_y dependence, so the in-plane transform collapses to a cosine transform over x. The Born split is the same as PRB (2.28b): Debye–Waller prefactor times the kernel e^{q_z²C}−1.",
        eq=r"$$S_{\mathrm{diff}}(q_x)\propto\frac{e^{-q_z^{2}\sigma^{2}}}{q_z^{2}}\int_{-\infty}^{\infty}\!dx\,\cos(q_x x)\bigl(e^{q_z^{2}C(x)}-1\bigr)$$",
        inline=r"Since \(C\) is even, the full-line integral is \(2\int_0^\infty\cos(q_x x)(\cdots)\,dx\). Constants are dropped as in the 2D toy.",
        scattering="The kernel depends only on C(x) and q_z. Raising σ changes both the prefactor and the kernel.",
        slider="q_z sets the kernel strength: larger q_z gives more diffuse weight. q_x max and the number of points set how finely the cosine transform is sampled.",
        limits="Born only: no DWBA, no resolution, no noise. The transform is cut at X_max = min(max(6ξ, 0.4L), L/2). This is a q_x scan at fixed q_z, the 1D analogue of the q-map, not a rocking geometry.",
    ),
    "inversion1d": Item(
        title="More about the 1D inversion",
        blurb="Recover C(x) from the Born scan by inverting the cosine transform. Dotted: the inversion. Dashed: C from the profile.",
        what="Given the Born kernel and σ, the cosine transform inverts exactly on the full q_x axis. A finite q_x window truncates the inverse, so short-range structure is smeared.",
        eq=r"$$e^{q_z^{2}C(x)}-1=\frac{2}{\pi}\int_0^{\infty}\!dq_x\,\cos(q_x x)\,\frac{S_{\mathrm{diff}}(q_x)}{2\,e^{-q_z^{2}\sigma^{2}}/q_z^{2}}$$",
        inline=r"Then \(C(x)=\ln(1+f)/q_z^{2}\), clipped to \(\pm5\sigma^{2}\). The scan is inverted at its single \(q_z\) setting.",
        scattering="Round trip: a noiseless scan from C(x) inverts back to C(x), up to the q_x cutoff and the taper.",
        slider="Raising q_x max improves short-range recovery. The profile's empirical C needs no scattering and is the reference for the draw.",
        limits="The phase of z is not recovered, only C. One q_z value is used for the inversion.",
    ),
    "bornagain": Item(
        title="More about the BornAgain multilayer model",
        blurb="A real DWBA engine (BornAgain 25) on a Mo/Si (or Fe/Si) multilayer with rough interfaces. Sheets of intensity at fixed q_z appear only when roughness is correlated from layer to layer.",
        what="Each interface has rms roughness σ, Hurst exponent h and in-plane correlation length η_x. Interfaces are tied together by an out-of-plane correlation length η_z: large η_z means every interface repeats the one below (conformal), small η_z means they are independent.",
        eq=r"$$C_{jk}(R)=\sigma^{2}\,e^{-\lvert z_j-z_k\rvert/\eta_z}\,e^{-(R/\eta_x)^{2h}}$$",
        inline=r"Conformal roughness puts diffuse intensity on Bragg sheets \(q_z=2\pi m/\Lambda\). The first sheet sits near \(\alpha=\arcsin(\lambda/2\Lambda)\), ignoring refraction.",
        scattering="Specular reflectivity is Parratt-like with a Névot–Croce roughness factor per interface. Off-specular intensity is the DWBA diffuse term summed over interfaces with the cross-correlation above, integrated over a ±1° out-of-plane detector window.",
        slider="η_z is the main knob: conformal gives sharp sheets, uncorrelated gives a smooth haze. Raising η_x narrows the sheets along q_x. Raising σ lowers the specular peaks and raises diffuse relative to specular.",
        limits="Cu Kα δ and β for Mo, Mo5Si3, Fe and Si come from f1 ≈ Z + f′ and NIST μ/ρ at bulk density, with λ fixed at 1.54 Å. The growth presets use the measured Mo/Si stacks of Jergel, Holý et al.; other thicknesses are placeholders. Not Artur's sample and not the neutron, magnetic model of the Fe/Si paper. Needs the optional BornAgain install; absent in the WebAssembly build.",
    ),
    "growth": Item(
        title="More about growth methods (sputtering vs MBE)",
        blurb="Picks how the stack was grown. Roughness then builds up layer by layer: each interface is rougher than the one below by a power law in deposited thickness, and the method sets the exponent, the amplitude and how faithfully each interface copies the one beneath it.",
        what="σ substrate is the starting roughness. A kinetic term σ_g (t/100 Å)^β grows with deposited thickness t and adds in quadrature. MBE: thermal atoms arrive gently and diffuse along the surface (conserved growth, β = 1/5, α = 2/3), with small σ_g and conformal interfaces. Sputtering: energetic, oblique atoms arrive ballistically (KPZ class, β ≈ 0.24, α ≈ 0.39), with larger σ_g and poorer replication, so η_z is short.",
        eq=r"$$\sigma(t)^{2}=\sigma_{\mathrm{sub}}^{2}+\Big[\sigma_{g}\,(t/t_{\mathrm{ref}})^{\beta}\Big]^{2},\qquad t_{\mathrm{ref}}=100\,\text{Å}$$",
        inline=r"Hurst h is the roughness exponent \(\alpha\). In the Family–Vicsek regime, before saturation, \(\sigma\propto t^{\beta}\) and the lateral length grows as \(\xi\propto t^{1/z}\) with \(z=\alpha/\beta\).",
        scattering="Rougher top interfaces damp the high-q_z Bragg peaks and Kiessig fringes in the specular curve. Short η_z (sputtering) spreads diffuse intensity off the Bragg sheets into a broad haze; conformal MBE stacks keep sharp sheets.",
        slider="Choosing a method loads that sample: Mo/Si, 50 periods with the measured Mo, Si and Mo5Si3 thicknesses, plus σ, β, σ_g, h, η_x and η_z. Adjust any of them afterwards. 'uniform' sets σ_g = 0, giving the old same-σ-everywhere stack. The line under the sliders shows σ at the substrate and at the top.",
        limits="Measured (Jergel, Holý et al., evaporated vs sputtered Mo/Si, ECM-18): layer and Mo5Si3 interlayer thicknesses, lateral ξ (80 vs 98 nm) and one σ per stack (4.5 vs 5.0 Å). σ_g is fitted so the rms σ over all interfaces matches that σ, assuming a 3 Å substrate. Evaporation stands in for MBE. Not measured there: β and h come from continuum growth classes (Barabási & Stanley, Fractal Concepts in Surface Growth, 1995), and η_z only follows their finding that sputtering replicates interfaces much worse. The sputtered sample's float-glass substrate is modelled as Si, and η_x is held fixed through the stack.",
    ),
    "cofe_pt": Item(
        title="More about the CoFe/Pt/CoFe/Al sample (Rianto et al. 2026)",
        blurb="The trilayer from Rianto, Nicholson, Kowacz, Kuświk, Bouchenoire, Hase & Atkinson, Commun. Phys. 9, 330 (2026): magnetron-sputtered Co10Fe90 7.5 nm / Pt d / Co10Fe90 3.5 nm / Al 7 nm on thermally oxidised Si, with Pt d = 2.1, 4.2, 6.4, 8.3 or 11.0 nm.",
        what="Layer thicknesses, densities and interface widths come from erf-step slab fits to the authors' published structural SLD profiles (Durham data archive, doi:10.15128/r2zs25x8540), which reproduce them to within 0.005 e/Å³. The lower CoFe/Pt interface is about 7 Å wide and the upper Pt/CoFe about 4 Å, as the paper states. The Al cap is partly oxidised, and its oxide differs between samples.",
        eq=r"$$\rho(z)=\rho_{\mathrm{sub}}+\sum_{j}\frac{\rho_{j+1}-\rho_{j}}{2}\Big[1+\operatorname{erf}\Big(\frac{z-z_j}{\sqrt{2}\,\sigma_j}\Big)\Big]$$",
        inline=r"Each interface \(j\) at height \(z_j\) is an error-function step of width \(\sigma_j\); the fit gives \(z_j\), \(\sigma_j\) and each layer's density \(\rho_j\).",
        scattering="Specular shows Kiessig fringes from the whole ~29 nm stack, modulated by the dense Pt layer, whose thickness sets the slower beat. With no repeat there are no Bragg sheets: off-specular intensity is a smooth haze along the Yoneda wings, strongest when the interfaces are correlated (large η_z).",
        slider="Pt spacer picks a sample. σ scale multiplies every fitted width. Hurst h, η_x and η_z are free because the paper's diffuse-scan fit values (Supplementary Table I) are not in the published data.",
        limits="Cu Kα optical constants scaled by fitted density. The paper's specular data were at the Pt L3 edge (11.564 keV), where Pt's fitted density reads about 18% low from anomalous dispersion, so Pt is kept at bulk density here. The 8.3 nm sample was not measured by reflectivity; it uses the mean of the others. Widths are treated as pure roughness (the paper found little intermixing). No magnetism: BornAgain cannot model the resonant, helicity-dependent Pt signal.",
    ),
    "wsi": Item(
        title="More about the W/Si multilayers (Salditt et al. 1996)",
        blurb="Five amorphous W/Si multilayers (60 bilayers, ~80–110 Å period) rf-sputtered at different Ar pressures and bias, from Salditt, Lott, Metzger, Peisl, Vignaud, Høghøj, Schärpf, Hinze & Lauer, Phys. Rev. B 54, 5860 (1996). Sample C was grown above the thermalization pressure and is much rougher.",
        what="Layer thicknesses, σ_Si, σ_W and SiO2 caps are the paper's reflectivity fits (Table II and Sec. II; ρ_Si = 2.0, ρ_W = 16 g/cm³). B and E are four 15-bilayer stacks with different periods. Lateral correlation follows the paper's diffuse analysis: logarithmic self-correlation for A, B, D, E (h → 0, ξ 900–1600 Å) and self-affine h = 0.7, ξ ≈ 150 Å for C.",
        eq=r"$$\langle h_i h_j\rangle(q_\parallel)\propto s(q_\parallel)\,e^{-\nu q_\parallel^{2}\lvert z_i-z_j\rvert},\qquad \xi_\perp=\frac{1}{\nu\,q_\parallel^{2}}$$",
        inline=r"Edwards–Wilkinson growth smooths short wavelengths fastest, so roughness at large \(q_\parallel\) is replicated over a shorter depth \(\xi_\perp\). For C the paper finds \(\xi_\perp\propto q_\parallel^{-1.37}\) instead.",
        scattering="Bragg sheets narrow at small q∥ and fade at large q∥ as ξ⊥ drops below the period. The rough, conformal sample C keeps sheets out to large q∥ but has a weak specular. The model's first Bragg peak gives 81, 82, 69, 82% for A, B, D, E against the paper's 84, 82, 70, 85%; C gives 62% against 40%, a fit the paper itself calls unsatisfactory.",
        slider="Pick a sample; h and η_x jump to the paper's values. 'paper vertical correlation' uses the q-dependent ξ⊥ above; untick it to use the η_z slider. σ scale multiplies all σ.",
        limits="Cu Kα, whereas the diffuse data used 1.354 Å. h = 0.1 stands in for the logarithmic correlation (BornAgain's spectrum vanishes at h = 0). B's ν is the mean of A, D and E (not evaluated in the paper). C's ξ⊥ is read off Fig. 6(b). Sample F, period fluctuations within a stack and the substrate's native oxide are not modelled.",
    ),
    "genx": Item(
        title="More about importing GenX fits",
        blurb="A fitted GenX model, rebuilt layer by layer in BornAgain. tools/genx_export.py runs inside GenX's own Python, evaluates your model script with the fitted parameter table, and saves the resolved stack and your scans as a JSON snapshot in data/genx/. Uploading a .hgx file in the sidebar runs the same exporter.",
        what="Each layer keeps GenX's thickness, its δ and β at the fit's wavelength (δ − iβ = r_e ρ λ²f/2π, the same formula as GenX's own interdiff_ba module) and the width of its top interface. GenX's interdiff model splits that width into roughness σ_r and interdiffusion σᵢ. The lateral parameters h, η_x and η_z map one-to-one onto BornAgain's self-affine roughness and common-depth cross-correlation.",
        eq=r"$$\sigma^{2}=\sigma_r^{2}+\sigma_i^{2},\qquad \langle h_i h_j\rangle\propto e^{-\lvert z_i-z_j\rvert/\eta_z}\,C_{h,\eta_x}(R)$$",
        inline=r"Both roughness and interdiffusion damp the specular by a Névot–Croce factor in the total \(\sigma\), but only the height fluctuations \(\sigma_r\) scatter diffusely. BornAgain has one \(\sigma\) per interface, so the specular uses \(\sigma\) and the diffuse uses \(\sigma_r\), as GenX does.",
        scattering="With total σ BornAgain's specular reproduces GenX's fit almost exactly, since both run Parratt with Névot–Croce on the same stack. Rocking and longitudinal scans are BornAgain's DWBA diffuse plus a Gaussian specular peak of width √((res/2)² + (detres/2)²), plus the background GenX fitted for that scan.",
        slider="Pick a snapshot; h, η_x, η_z and σ scale jump to the fitted values and can then be changed. 'Diffuse σ' switches the diffuse roughness between σ_r (GenX's choice) and total σ. 'Compare off-specular scans' runs the slower diffuse scans; specular updates live.",
        limits="BornAgain's diffuse intensity is not on GenX's absolute scale, so one factor per scan is fitted to your data (median log ratio away from the specular ridge), or to GenX's curve for simulation-only scans. GenX's DWBA and BornAgain's differ in detail (GenX integrates in q_y and Taylor-expands the roughness term), so the diffuse shapes should agree closely but not exactly. Only interdiff/spec_nx-style X-ray models with one Sim call per dataset are supported; magnetic and neutron models are not.",
    ),
    "sweep": Item(
        title="More about the diagnostic sweep",
        blurb="Locks the current left-hand surface and sweeps one measurement knob at a time. Scores fitted C(R) and (σ, ξ, h) against the true surface — never RMSE of a rebuilt z(x,y). Click Run sweep; sliders do not trigger it.",
        what="Scattering measures intensity, not phase of z̃, so there is no unique z(x,y) to score against (ch. 3–5). The honest accuracy measures are relative errors on the isotropic parameters and the shape of C(R) (or S(q∥)) over the measured window. The knee is the first grid point (walking from the good end) where |Δξ|/ξ exceeds a threshold (default 10%). The limiter is whichever swept quantity is closest to, or past, that knee at the current settings.",
        eq=r"$$e_\sigma=\lvert\hat\sigma-\sigma\rvert/\sigma,\quad e_\xi=\lvert\hat\xi-\xi\rvert/\xi,\quad e_h=\lvert\hat h-h\rvert,\quad \mathrm{RMS}\log C=\bigl\langle[\ln C_{\mathrm{fit}}-\ln C_{\mathrm{true}}]^{2}\bigr\rangle^{1/2}$$",
        inline=r"Specular has no \(q_\parallel\): \(\xi\) and \(h\) are unidentified. An auxiliary noiseless rocking kernel in the live table is a cheat, not a recovery from the specular scan.",
        scattering="Each sweep point reuses the same forward model + fit as the two-column view. Coherence multiplies C by e^{−R/ξ_coh} in the detector only. Resolution convolves I(q). Noise mixes Poisson counts. Incidence sets kinematics (and footprint). Scan type is discrete: rocking/q-map have q∥; specular does not.",
        slider="Run sweep is a button, not a slider. The surface (σ, ξ, h, family, N, L, seed, islands) is locked at click time. Hold-ideal freezes the other knobs at noiseless / Δq=0 / ξ_coh=2000 Å / rocking while one axis walks. Cached plots stay until you run again; the main view is not recomputed.",
        limits="Illustrative, not experimental data. qz_min/qz_max are derived, not swept as live controls; rock_range_deg is the optional q-window. N is the current grid (≤96 in WASM). A full 6-axis × 8-point sweep is tens of forward+fit calls and is slow in Pyodide — pick one axis (coherence) there.",
    ),
    "json": Item(
        title="More about session JSON",
        blurb="Snapshot of the sliders for reproducibility. Session only — nothing is written to disk unless you copy it.",
        what="A dict with illustrative=True and not_experimental_data=True so a pasted file cannot be mistaken for a measurement.",
        eq=r"$$\text{params}=\{\text{surface},\ \text{measure}\}$$",
        inline=r"No hidden state: the seed in the JSON is the surface seed; detector noise uses \(\mathrm{seed}+17\).",
        scattering="Does not enter physics.",
        slider="Updates after every refresh. Copy from the box if you want to quote a setting.",
        limits="Not a NeXus file. No units metadata beyond the comments in this page.",
    ),
    "engine": Item(
        title="More about the scattering engine",
        blurb="Heightmap: phase-screen FFT of the actual surface. Analytic: closed-form Born/DWBA kernel for a Gaussian surface.",
        what="The two agree when averaged over Gaussian realisations (tested). Only the heightmap engine can scatter from islands and shows speckle.",
        eq=r"$$I_{\mathrm{heightmap}}\to\ \frac{e^{-q_z^{2}\sigma^{2}}}{q_z^{2}}\int d^{2}R\,\bigl(e^{q_z^{2}C}-1\bigr)e^{-i\mathbf{q}_\parallel\cdot\mathbf{R}}\quad(\text{ensemble average})$$",
        inline=r"Differences of a few percent come from the finite periodic box (\(q_\parallel<2\pi/L\) is unresolved) and from the discrete grid.",
        scattering="Analytic has no box: it resolves any q∥ but cannot represent non-Gaussian surfaces.",
        slider="Switch to analytic with islands on: the detector stops responding to the islands.",
        limits="Analytic uses the closed form on an R grid of max(6ξ, 0.45L).",
    ),

    "qpar": Item(
        title="More about the q∥ range",
        blurb="Upper end of the in-plane q axis (Å⁻¹). The lower end is the box resolution 2π/L.",
        what="ξ and h show up near q∥ ~ 1/ξ and in the power-law tail q∥^{−(2+2h)}. The scan must reach there.",
        eq=r"$$q_\parallel\approx k\cos\alpha\,\sin 2\theta_f,\qquad \tilde C(q_\parallel)\sim q_\parallel^{-(2+2h)}\ \ (q_\parallel\gtrsim 2\pi/\xi)$$",
        inline=r"\(q_\parallel=0.157\) Å⁻¹ needs \(2\theta_f\approx 2.2^{\circ}\) at 1.54 Å.",
        scattering="Too small a range: ξ and h are unidentified. The Nyquist limit π/dx = π N/L caps it for the heightmap.",
        slider="Narrow it to 0.05 Å⁻¹ with ξ=40 Å and watch the fit errors on ξ, h grow.",
        limits="Coplanar rocking cannot reach this range; that is why the in-plane scan exists.",
    ),

    "nreal": Item(
        title="More about realisations averaged",
        blurb="Number of independent surfaces (same statistics, different seeds) averaged by the heightmap engine. The first is the displayed map.",
        what="A single realisation has chi-square speckle in each q∥ ring; averaging approaches the ensemble result.",
        eq=r"$$\sigma_{\mathrm{rel}}(I)\approx 1/\sqrt{N_{\mathrm{pix}}(q_\parallel)\,N_{\mathrm{real}}}$$",
        inline=r"\(N_{\mathrm{pix}}\) is the number of FFT pixels in the ring at \(q_\parallel\); it grows with \(q_\parallel\).",
        scattering="Real experiments average over a large illuminated area; this mimics that. Set to 1 to see one surface's own speckle.",
        slider="Raise it to smooth small-q∥ scatter; cost grows linearly.",
        limits="Extra realisations share the statistics, not the displayed map.",
    ),

    "sample": Item(
        title="More about sample length",
        blurb="Sample length along the beam (mm). With the footprint option on, it limits how much of a grazing beam can be intercepted.",
        what="Footprint length is H/sinα. Once it exceeds the sample length the specular signal drops and the diffuse gain saturates.",
        eq=r"$$\alpha_{\mathrm{spill}}=\arcsin\!\bigl(H/L_s\bigr)$$",
        inline=r"For \(H=50\) µm and \(L_s=10\) mm, \(\alpha_{\mathrm{spill}}\approx0.29^{\circ}\).",
        scattering="Below α_spill the specular curve rolls off as sinα.",
        slider="Shrink the sample to 1 mm and look at the low-q_z end of the specular scan.",
        limits="Flat beam profile, no divergence.",
    ),
}


REQUIRED_KEYS = tuple(ITEMS.keys())
