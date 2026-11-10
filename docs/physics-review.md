# Physics review of the xray-scattering app

Reviewed against Renaud, Lazzari & Leroy, *Surf. Sci. Rep.* **64**, 255 (2009) (the "2009 review"), checked numerically with the scripts in [`physics-review/`](physics-review/). Page numbers are the journal's.

**Read in detail:** §5.2.8 (Névot–Croce), §5.4.1–5.4.2 (DWBA vs Born, single rough surface), §5.4.6–5.4.7 (validity, improvements). **Only headings so far:** §6 (particles, form/structure factors, DA/LMA/SSCA) and §9 (in-situ growth). Everything below about islands rests on the project's own Physica A notes plus the review's headings, not a full read of §6.

## Verdict

The closed-form kernels are correct. The way they are wired into the detector model is not, and the default view is dominated by an artifact. The most serious problems are:

1. The default rocking curve is a footprint artifact, not a roughness measurement.
2. The island layer never reaches the detector.
3. The specular footprint factor has the wrong form.
4. The fit reports error bars that mean nothing.

## What is correct (verified)

| Item | Check | Result |
|---|---|---|
| Self-affine C(R)=σ²exp[−(R/ξ)^{2h}], g=2σ²−2C | Review Eq. 121–123 (p.285) | Matches. D_s=3−h also matches. |
| Born diffuse kernel (1/q_z²)e^{−q_z²σ²}∫R dR J0(q∥R)(e^{q_z²C}−1) | Review Eq. 112 minus the δ(q∥) coherent term (Eq. 113), p.284 | Matches, up to dropped constants. |
| Specular R ∝ q_z⁻⁴ e^{−q_z²σ²} | Review Eq. 116 | Matches (before footprint, see below). |
| `hankel0` | Gaussian C: analytic ξ²/2·e^{−q²ξ²/4} | Relative error ≤ 8×10⁻⁴. |
| `hankel0`, h=0.5 | Analytic ξ²/(1+q²ξ²)^{3/2} | 0.3–3.7 % (taper and cusp). Acceptable. |
| Kernel → qz²·C̃(q) as q_zσ→0 | | Full/linear ratio: 1.00 at q_zσ=0.05; 1.01–1.05 at 0.25; 1.2–2.1 at 1.0 (rising with q∥). The linear regime holds only for q_zσ ≲ 0.3. |
| `fresnel_rt` | α_c=√(2δ)=0.2034°; \|T\|²=4.000 at α_c for β=0; \|R\|²→(α_c/2α)⁴ | Correct. Absorption gives a peak of 3.6 near α_c. |
| Rocking geometry | q_x=k(cosβ−cosα), q_z=k(sinα+sinβ) | Correct, and the small-angle form agrees. |
| Capillary g(R)=B ln(1+R/a), capped at the IR cutoff | | Implemented as written. |
| FFT surface generator | Ensemble-mean C(R) over 24 seeds vs target | 0.94× at R=6 Å, falling with R; the shortfall is consistent with the finite-box bias in §6, not a generator error. I did not check the PSD directly. |

## Problems, most serious first

### 1. The default rocking curve is entirely a footprint artifact — **wrong**
- With the footprint box ticked, the default rocking curve falls by a factor of 3 across the scan. With it unticked, **I_max/I_min = 1.000**.
- The curve is 1/sin α_i. The roughness spectrum contributes nothing visible.
- Cause: the scan covers |q_x| ≤ 6×10⁻⁴ Å⁻¹. For ξ=40 Å, 1/ξ = 0.025 Å⁻¹, so the scan samples under 3 % of the knee of the PSD. The Hankel grid cannot even resolve it: R_max=240 Å gives π/R_max ≈ 0.013 Å⁻¹, 20× larger than the scan.
- Over the whole UI range (λ 0.7–2.0 Å, α ≤ 1.2°, rock ≤ 0.8°) the largest reachable q_x is **0.0052 Å⁻¹**, below 1/ξ even at ξ=120 Å. **Coplanar rocking can never identify ξ or h for any ξ the UI allows.** In a real GISAXS experiment, q∥ comes from the in-plane exit angle 2θ_f (q∥ ≈ 0.157 Å⁻¹ needs 2θ_f ≈ 2.2°), not from rocking.
- This is why the default fit fails. It returns σ=0.3, ξ=240, h=0.15 (all at bounds) with errors of 10⁶–10⁹.

### 2. The island/pit layer never reaches the detector — **inconsistent**
- `simulate_measurement` uses only the analytic Gaussian-family C(R). The surface heightmap is not read at all.
- Verified: intensity with islands minus intensity without = **0.0** to machine precision.
- The displayed map with islands has rms 7.35 Å while the σ slider says 5.0.
- The docs (`docs/maths/07-islands-pits.md`) have the right physics (two-level, non-Gaussian, form factor × structure factor, sin²(q_zΔ/2)). None of it is implemented.

### 3. Specular footprint factor — **wrong**
- The app multiplies the specular curve by 1/sin α. The 2009 review's Eq. 116 (p.284) has **no** extra factor: the footprint cancels (A₀ = A_i sinα_f).
- Measured effect: the specular curve is multiplied by 163 at q_z=0.05 and by 41 at q_z=0.2 (a 4× tilt).
- A real footprint correction goes the other way. A beam larger than the sample at low α *reduces* the signal by min(1, L_s sinα / w).
- For diffuse scattering, 1/sin α_i is legitimate for an infinitely large sample (Eq. 114), but the app has no saturation for a finite sample, so it diverges at low α.

### 4. DWBA is only partly implemented — **incomplete**
- The review (Eq. 119–120, p.284–285): the incoherent cross section is |t_i|²|t_f|²·S(q∥,q_{z,1}), with S using the **transmitted** q_{z,1}=k_{z,1}^i+k_{z,1}^f and the exponent e^{−½(q_{z,1}²+q*_{z,1}²)σ²}. The app multiplies by |T|²|T|² but keeps the vacuum q_z in S. The app's own docs admit this.
- The q-map applies |T|⁴ using α_i=α_f=q_z/2k. At fixed α_i, α_f is set by q_z, so the correct factor is |T(α_i)|²|T(α_f)|². This also misplaces the Yoneda peak. At α_i=0.4° the correct |T_f|² peaks at 3.6 near α_c.
- Specular uses plain Debye–Waller. The review (Eq. 60–61, p.276; p.285) says to use Névot–Croce, e^{−q_z q_{z,1} σ²}, which is exactly 1 below α_c. At σ=5 Å the difference is ≤ 2 %, so this is minor for the defaults but matters for σ ≳ 15 Å or near α_c.

### 5. The fit's error bars are meaningless and σ is not identifiable — **statistically wrong**
- On matched, noiseless data (ξ_coh=2000, Δq=0, no footprint) the fit gives σ=5.215±0.003, ξ=39.62, h=0.505. The ±0.003 comes from noiseless data and says nothing.
- The normalised curves for σ=1, 3, 8, 12 differ from σ=5 by at most 0.1–1.2 %. σ is carried by the absolute scale and the q_z dependence, which the normalised single-q_z fit throws away.
- The review (p.285) says the correct route to σ is **two or more out-of-plane angles**, and that H should come from the power-law tail at q∥ ≥ 2π/ξ.
- With the default settings the data contain ξ_coh damping, resolution blur and footprint that the fit model lacks, so it hits all its bounds.

### 6. Smaller points
- **Validity (review p.290):** DWBA needs k_{iz}σ ≪ 1 and ξ k_{iz}²/k₀ ≪ 1. The second is fine everywhere (≤ 0.21 at the extremes). The first fails in the q-map: σ=12 Å at q_z=0.22 gives k_zσ=1.3. The UI should warn.
- **Coherence length** is applied as e^{−R/ξ_coh} on C(R). Applying it to the kernel (the Fourier transform of a Lorentzian resolution) differs by ≤ 3 % even at q_zσ=1.6, so this is a minor concern. It also double counts with the separate Δq convolution.
- **Finite-box bias in C from the map:** the ensemble-mean empirical C falls below the target by ≈ (1/A)∫C d²R ≈ 1.7 Å². It reaches 0.63× the target at R=69 Å and goes negative past about 100 Å. L/ξ=10 is too small for a faithful "C from map".
- **Variance rescale:** the generator rescales every realisation to exactly σ². The raw sample variance is 0.964σ² with 16 % scatter, so the rescale hides honest sampling noise.
- **Capillary family:** B is a free knob with no k_BT/γ, so η is not tied to q_z the way real capillary-wave theory requires.
- **Hankel low-h limit:** for small h the tail of exp(−(R/ξ)^{2h}) extends past the R grid, and the cosine taper then distorts the low-q PSD.

## How to modernise

Ordered by value for effort.

1. **Replace the analytic kernel with a per-realisation Kirchhoff/phase-screen calculation.**
   - Compute F(q∥,q_z)=∫d²r e^{−iq∥·r} e^{−iq_z z(r)} by FFT and set I ∝ |F|²/q_z².
   - Averaged over realisations of a Gaussian field this reproduces e^{q_z²C} exactly (so Eq. 112 stays as the test).
   - It uses the displayed heightmap, so islands and pits work with no Gaussian assumption.
   - It gives speckle for free, which fixes the misleading "rebuild" story: with coherent illumination the speckle pattern *does* carry realisation-specific information.
2. **Proper GISAXS geometry.** Map pixels (2θ_f, α_f) to (q_x,q_y,q_z) at fixed α_i and use |T(α_i)|²|T(α_f)|² with transmitted q_{z,1}. Add a Névot–Croce specular channel and finite-sample footprint saturation.
3. **Real materials.** Take δ, β from tabulated optical constants for a chosen material and energy, instead of fixed Pyrex-like numbers.
4. **Particles and islands, done properly.** Use form factor × structure factor with the decoupling and local-monodisperse approximations (review §6.3–6.4), and the four-term DWBA for supported particles. Cross-check against BornAgain, the maintained open-source successor to IsGISAXS (verify install on your Python version).
5. **Honest inference.** Fit multiple q_z jointly with a Poisson likelihood and report posteriors or at least profile likelihoods. Show σ–ξ–h degeneracies explicitly instead of ±0.003.
6. **PSD-first roughness models.** Offer the K-correlation (ABC) model alongside the Sinha stretched exponential; the review (p.285) notes the latter has no closed-form PSD and a log divergence at h=0.
7. **Reflectivity.** For layered samples, a Parratt recursion with Névot–Croce, as used by refnx, GenX and refl1d.

## Questions for you

- Which direction first: only fix the errors above, or also move to the heightmap-based forward model (item 1)?
- Is the target a real sample (then q ranges and materials matter) or a teaching toy (then the UI should steer users away from the dead rocking regime)?
- Should the island/pit part follow the Physica A route (form factor × structure factor) or the Kirchhoff route?

---

## Status after the fixes (this branch)

| Problem above | What changed | Evidence |
|---|---|---|
| 1. Rocking curve was a footprint artifact | New default **in-plane scan** (q∥ from the in-plane exit angle, α_i=α_f) reaching `q∥,max` (default 0.25 Å⁻¹). The coplanar rocking scan is kept, labelled legacy. | `test_inplane_scan_is_not_a_footprint_artifact`, `test_legacy_rocking_cannot_reach_inverse_correlation_length` |
| 2. Islands never reached the detector | New **heightmap engine**: I(q) = ⟨\|F−⟨F⟩\|²⟩/(A\|q_z1\|²) with F the FFT of e^{−iq_z1 z}. It uses the displayed map plus extra realisations. | `test_islands_reach_the_heightmap_detector_not_the_analytic_one`; specular dips at q_zΔ=π |
| 3. Specular footprint | Removed the 1/sinα. Specular now has finite-sample spill-over min(1, L_s sinα/H); diffuse has min(1/sinα, L_s/H). | `test_specular_has_no_footprint_factor_for_a_large_sample`, `test_small_sample_clips_low_angle_specular` |
| 4. DWBA incomplete | Eq. 119–120: \|t_i t_f\|² and the transmitted q_z1=k_z1^i+k_z1^f (complex, so e^{−Re(q²)σ²} and e^{\|q\|²C} come out right). q-map uses fixed α_i with rows in α_f, so the Yoneda band sits at α_c. Specular is Fresnel × Névot–Croce. | `test_heightmap_matches_analytic_with_complex_qz1`, `test_qmap_shows_yoneda_band_at_critical_angle`, `test_specular_is_nevot_croce…` |
| 5. Fit | **Joint fit** to scans at α, 1.5α, 2.25α in log-intensity with a free scale; errors from the Jacobian with a stated 3 % floor, inflated by √(χ²/dof). χ²/dof, bound hits and degeneracy are reported. Specular returns σ only. | `test_analytic_engine_is_self_consistent`, `test_low_incidence_makes_sigma_poorly_determined` |

**Engine agreement (tested):** the heightmap ensemble reproduces the analytic Born/DWBA kernel to within 10 % over q∥ = 0.04–0.25 Å⁻¹ at L=768 Å, including complex q_z1 (Eq. 120). Typical agreement was 3–6 %; at L=384 Å it is ~10 % because of the finite periodic box.

**What the fit now returns on defaults** (σ=5, ξ=40, h=0.5, 4 realisations): σ=5.03, ξ=36.9, h=0.54, with χ²/dof≈6, which is flagged. The ξ bias of about −8 % is real; it is the finite-box and ensemble-size effect, not a bug, and the reported error bars (a few tenths of a percent) are a lower bound.

### Still open
- Real optical constants (δ, β are still fixed Pyrex-like numbers).
- Cross-check against BornAgain, and the particle route (form factor × structure factor, decoupling/LMA).
- K-correlation (ABC) roughness model, and a Parratt recursion for layered samples.
- Capillary family still has a free B with no k_BT/γ.
- Small-h tail truncation in the analytic Hankel integral.
- `xi_coh` only affects the legacy rocking scan; the box size L now sets the coherent patch.
