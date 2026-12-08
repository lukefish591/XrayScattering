# X-ray scattering (nested in cardsharpner)

Masters project workspace for **simulated X-ray scattering data models**. This folder is self-contained: poker code in the rest of the repo is unrelated and unused here.

Physics models and experimental pipelines are intentionally not stubbed in. Literature, an intro course, and a maths primer live under `docs/`.

## Setup

Work **from this folder** (`xray-scattering/`), not the repository root.

Python 3.11+ (developed against 3.12).

```bash
cd xray-scattering
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

Pinned versions from a working install are in `requirements.lock.txt`:

```bash
python -m pip install -r requirements.lock.txt
python -m pip install -e ".[dev]"
```

Confirm the stack:

```bash
xray-scattering-env
pytest -q
```

Intro course toys (venv on, still in this folder):

```bash
cd course
python 01_kinematics.py
```

Explorations of surfaces and correlation functions: [`explorations/`](explorations/README.md).

Live two-panel toy (surface + simulated detector) in the browser:

```bash
python -m app
# or: panel serve app/main.py --port 5009
```

Opens at http://127.0.0.1:5009 . Everything in the app is **illustrative**, not measured data.

The app has three tabs:

- **Explore** builds up from the growth equation to the power laws on the log plots of Salditt et al., PRB 54, 5860 (1996), in seven stages. It starts with growing a 1D interface (w ∝ t^β), then shows the spectrum (P ∝ q⁻²), a W/Si stack and ξ⊥ ∝ q⁻ᶻ, specular q_z⁻⁴ and diffuse scattering from one line, and Bragg-sheet widths. It ends with 2D surfaces, where log roughness gives γ = 2 − q_z²B, and the paper's samples A–E. A ledger collects every measured exponent beside theory and the paper. All stages are numpy, so they also run in the Pyodide build. Code: `app/explore.py`, `sim/growth.py`, `sim/multilayer2d.py`, `sim/powerlaws.py`.
- **Lab** holds the earlier tools: Live view, Diagnostic sweep, 1D surface and BornAgain multilayer.
- **Measured** shows the lab's GISAXS maps of the Pd and CuMn films (XSACT `.edf`, read with fabio). It has line cuts, plus incidence and critical angles taken from each map's specular and Yoneda. It appears only when `data/experimental/xsact_pd_cumn_2026-11/` is present (git-ignored; see `docs/context/2026-11_xsact_pd_cumn.md`).

The last Explore stage shows BornAgain results precomputed into `app/data/wsi_bornagain.npz`. Regenerate them (about 7 min) with:

```bash
python tools/precompute_wsi_bornagain.py
```

Static in-browser build (Pyodide; for `xray.cardsharpener.com`):

```bash
bash web/build.sh
cd web/dist && python -m http.server 8010
```

Jupyter (optional):

```bash
jupyter lab
```

## Layout

| Path | Purpose |
| --- | --- |
| `src/xray_scattering/` | Installable package: env check plus `sim/` (surface, Born/DWBA toys, invert) |
| `tests/` | Env smoke tests plus surface / Born / invert checks |
| `docs/papers/` | PRB 1988 and Physica A 1996 PDFs |
| `docs/paper-takeaways.md` | Reading notes for both papers |
| `docs/paper-equations.md` | Working equation sheet |
| `docs/intro-course.md` | 8-module intro course |
| `docs/maths/` | Maths primer (9 chapters + numeric checks) |
| `course/` | Course toys (`docs/course/`; run from this symlink) |
| `explorations/` | Illustrative surface / C(R) / scattering diagrams |
| `app/` | Panel browser toy: live surface + simulated lab |
| `web/` | Pyodide convert script, wrangler config, static dist (gitignored) |
| `docs/experiment-questionnaire.md` | Geometry / sample questions before modelling |
| `docs/context/` | Extra experiment notes you add |
| `data/experimental/` | Measured data you provide later (gitignored) |
| `data/simulated/` | Model outputs (gitignored) |

**Math in Markdown:** display equations use `$$...$$` (KaTeX). In-sentence math is HTML/unicode (`<sub>`, `<sup>`, ∣, ∗) so Cursor preview does not treat `_` and `*` as emphasis.

## Next steps

1. Fill `docs/experiment-questionnaire.md` for the actual sample and scans.
2. Drop experimental files under `data/experimental/` and describe them in `docs/context/`.
3. Implement scattering models in `src/xray_scattering/` against those notes and the papers — not against placeholder physics or the course toys.
