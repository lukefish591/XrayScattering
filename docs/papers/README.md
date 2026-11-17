# Papers and literature

PDFs used for the course and primer:

- [Phys. Rev. B **38**, 2297 (1988)](PhysRevB.38.2297.pdf) — Sinha, Sirota, Garoff, Stanley, continuous roughness / Born / DWBA.
- [Physica A **231**, 99 (1996)](1-s2.0-0378437196000854-main.pdf) — islands and pits, citing the 1988 theory.

Narrative notes: [paper-takeaways.md](../paper-takeaways.md). Equation sheet: [paper-equations.md](../paper-equations.md).

## Sample models in the app's BornAgain tab

Each sample in the BornAgain tab's **sample** selector comes from one of these sources.
The module docstrings hold the full parameter provenance.

### CoFe/Pt/CoFe/Al trilayers — Rianto et al. (2026)

- [Rianto2026_CommunPhys_9_330.pdf](Rianto2026_CommunPhys_9_330.pdf): D. Rianto, B. Nicholson, M. Kowacz, P. Kuświk, L. Bouchenoire, T. P. A. Hase, D. Atkinson, "The role of proximity induced magnetization in interlayer coupling in ferromagnetic/heavy metal/ferromagnetic multilayers", *Commun. Phys.* **9**, 330 (2026), doi:[10.1038/s42005-026-02761-x](https://doi.org/10.1038/s42005-026-02761-x). Open access, CC BY 4.0. From the user's professor.
- Data: "Data for Manuscript.zip", Durham University archive, doi:[10.15128/r2zs25x8540](https://doi.org/10.15128/r2zs25x8540) (md5 `0f35813da92ff2eb86f48c67168e2d27`). Not committed; download it to re-run the fit.
- Used for: layer thicknesses, densities and interface widths, from erf-step fits to the published structural SLD profiles ([explorations/09_rianto_sld_fit.py](../../explorations/09_rianto_sld_fit.py)). Code: `src/xray_scattering/sim/cofe_pt.py`.
- Not used: Supplementary Table I (diffuse-fit correlation lengths) isn't in the archive. The resonant magnetic (XRMR) results can't be modelled in BornAgain.

### Sputtered W/Si multilayers — Salditt et al. (1996)

- [PhysRevB.54.5860.pdf](PhysRevB.54.5860.pdf): T. Salditt, D. Lott, T. H. Metzger, J. Peisl, G. Vignaud, P. Høghøj, O. Schärpf, P. Hinze, R. Lauer, "Interfacial roughness and related growth mechanisms in sputtered W/Si multilayers", *Phys. Rev. B* **54**, 5860 (1996), doi:[10.1103/PhysRevB.54.5860](https://doi.org/10.1103/PhysRevB.54.5860).
- Used for: samples A–E. Table II and Sec. II give thicknesses, σ_Si, σ_W, SiO2 caps and densities. Secs. IV–V give the Edwards–Wilkinson cross-correlation (ν_Si, ν_W), and Fig. 6(b) gives sample C's ξ⊥ ∝ q^-1.37. The same sections give the lateral ξ and the logarithmic or h = 0.7 self-correlation. Code: `src/xray_scattering/sim/wsi_salditt.py`.
- Check: the model's first Bragg peak (81/82/69/82 %) matches the paper's 84/82/70/85 % for A/B/D/E (`tests/test_wsi_salditt.py`).

### Mo/Si growth-method presets (sputtering vs MBE)

- M. Jergel, V. Holý, E. Majková, Š. Luby, R. Senderák, H. J. Stock, D. Menke, U. Kleineberg, U. Heinzmann, "Comparison of interface quality in evaporated and sputtered Mo/Si multilayers for X-UV optics", ECM-18 abstract ([ecm18.ecanews.org/ecm/abstract/a/7/7.html](https://ecm18.ecanews.org/ecm/abstract/a/7/7.html)); no PDF. Used for: both stacks (Mo, Si, Mo5Si3 thicknesses, 50 periods), lateral ξ 80 and 98 nm, σ 4.5 and 5.0 Å, and the finding that sputtered interfaces replicate worse.
- A.-L. Barabási, H. E. Stanley, *Fractal Concepts in Surface Growth* (Cambridge University Press, 1995); no PDF. Used for: growth exponents β and Hurst α (MBE β = 1/5, α = 2/3; KPZ β ≈ 0.24, α ≈ 0.39).
- Code: `GROWTH_METHODS` in `src/xray_scattering/sim/bornagain_fesi.py`.
