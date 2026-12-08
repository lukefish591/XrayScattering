# Pd and CuMn films: XSACT GISAXS maps (25–26 Nov 2026)

From Steve (lab GISAXS), sent Dec 2026 as "qspace files.zip". Files are git-ignored under
`data/experimental/xsact_pd_cumn_2026-11/{large,small}_beam/{edf,png}/`.
Loader: `xray_scattering.data.xsact`; cuts and calibration: `xray_scattering.data.cuts`;
app: **Measured** tab (`app/measured.py`).

## Instrument (from the EDF headers' `*_init_value` fields)

Pilatus3 300K (S/N 3-0263), 172 µm pixels, sample–detector 2497.3 mm, Cu Kα λ = 1.54189 Å,
direct beam at pixel (39.5, 608.5), detector untilted (δ = γ = 0). 600 s per map.
"Large beam" maps (`Pd_SAXS_*`, `CuMn_SAXS_*`, ω = 0.1–0.7°) and "small beam" maps
(`*_rep_SAXS_*`, ω = 0.1–0.6°, narrower slits). The ω in each name is the header's `Omega`.

## What XSACT did

See Xenocs' "XSACT Image operations: Grazing incidence" (PDF from Steve; not in the repo):
pixel → lab q → rotate by ω → divide by cos³ of the angle to the detector normal → 2D
histogram on a (signed Q_xy, Q_z) grid with step 2.807×10⁻⁴ Å⁻¹ (one PONI pixel). Empty
bins are NaN. `AveragePixels = False`, so bins are sums. Rows run from the largest Q_z down.
The plain `PSize_1`, `SampleDistance`, `Center_1/2` header fields were rewritten in q units:
use only the `*_init_value` ones.

Raw frames came only as PNGs, so counts and per-pixel errors cannot be recovered; ask for
the raw `.edf` frames to redo the reduction.

## Checks done here

- **Geometry.** The header values through `sim.detector` (stage 8) reproduce XSACT's axis
  limits to within 3–4 bins (XSACT's detector-edge mask), *if* the raw frame is 639 rows
  tall. A standard Pilatus 300K has 619; the raw-image PNGs are ~639 rows tall too. Possibly
  a stitched two-position frame — worth asking.
- **Normalisation.** `TransmittedFlux` changes 2–3× with ω and differs ~3× between the two
  samples at the same slits, because the sample shadows the monitor in grazing incidence.
  Dividing by it makes the large/small ratio scatter from 0.05 to 0.26; dividing by exposure
  alone gives a smooth 2.7–5 (footprint). The app shows counts/s by default.
- **Incidence angle** from the specular, Q_z = 2k sin α_i (direct beam at Q_z ≈ 0.0004):
  Pd large beam α_i = ω + 0.076°, Pd small beam ω + 0.058° (each ±0.002° across ω);
  CuMn within 0.02° of ω. The Pd sample was misaligned by ~0.06–0.08°.
- **Critical angle** from the Yoneda, Q_z = k(sin α_i + sin α_c), using maps with α_i > α_c
  (below that the diffuse maximum sits lower):
  Pd 0.428° (large) / 0.436° (small) vs 0.468° bulk → ρ_e ≈ 0.85 of bulk;
  CuMn 0.369° / 0.367° vs 0.414° bulk (10 % Mn assumed) → ρ_e ≈ 0.79 of bulk.
  The two beam sizes agree, which supports the method.
- CuMn at ω ≥ 0.5° shows a second diffuse maximum near Q_z ≈ 0.13 Å⁻¹ beside the rod:
  correlated roughness through a film, worth modelling.
