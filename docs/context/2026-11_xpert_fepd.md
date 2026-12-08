# FePd_Diffuse: X'Pert specular and diffuse scans (24–25 Nov 2026)

Files: `data/experimental/xpert_fepd_2026-11/` (git-ignored). Reader: `xray_scattering.data.xpert`.
GenX model: `tools/genx_fepd_xpert.py`.

## Instrument

PANalytical X'Pert Pro MRD (PW3050/65 goniometer, MRD cradle), point detector.
Cu Kα₁, λ = 1.540598 Å, monochromator, no Kα₂. 45 kV / 40 mA. Fixed divergence slit 0.19 mm.
Programs from Tom Hase's folder (`Diffuse_Batch.xrdmp`).

## Scans

| File | Scan | Range | Step | Time/step |
| --- | --- | --- | --- | --- |
| `Specular_FePd.csv` | 2θ–ω | 2θ 0.1–5° | 0.01° | 22 s |
| `Specular_Off_Spec_7Hr_FePd_Diffuse.csv` | 2θ–ω, ω offset −0.1° | 2θ 0.1–5° | 0.01° | 44 s |
| `rocking_175_long_FePd_Diffuse.csv` | ω at 2θ = 1.75° | 0–1.75° | 0.01° | 52.7 s |
| `rocking_175_short_FePd_Diffuse.csv` | ω at 2θ = 1.75° | 0.775–0.975° | 0.002° | 17.6 s |
| `rocking_25_long_FePd_Diffuse.csv` | ω at 2θ = 2.5° | 0–2.5° | 0.01° | 52.7 s |
| `rocking_25_short_FePd_Diffuse.csv` | ω at 2θ = 2.5° | 1.15–1.35° | 0.002° | 17.6 s |
| `Rocking_23.csv` | ω at 2θ = 2.3° | 0.005–2.295° | 0.01° | 13.2 s |

Intensity is counts per step. The reader divides by time per step (counts/s) with √N errors.
`Rocking_23.csv` has no sample ID and a stale "rutile TiO2" unit cell; its Yoneda wings match
the FePd scans, but it is not yet confirmed to be the same sample, so it is left out of fits.

## What the data show

- Specular critical edge at 2θ ≈ 0.94° (θ_c ≈ 0.47°). Yoneda wings in every rocking curve at
  ω ≈ 0.43° and 2θ − 0.43°. Both fit an Fe–Pd film (θ_c ≈ 0.39° Fe, 0.47° Pd).
- Below 2θ ≈ 0.7° the specular rises with angle: the beam overfills the sample (footprint).
- True specular = specular − offset scan (time-normalised). It is above noise only to 2θ ≈ 2.4°
  and falls ~2.5 decades faster than Fresnel by then: σ of order 10–15 Å. No clear Kiessig
  fringes; a weak shoulder near q ≈ 0.13 Å⁻¹.
- The offset scan has a hump at 2θ ≈ 2.9° (q ≈ 0.21 Å⁻¹) that the true specular lacks:
  conformal (correlated) roughness, so a ~30 Å scale in the vertical structure.

## Nominal structure

Not supplied. The GenX model guesses substrate / FePd / iron oxide; see the script docstring.
