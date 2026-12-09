"""Build the static Pyodide Panel app into web/dist.

Usage (from xray-scattering/):

    python -m app.build_static
    # or: bash web/build.sh
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"
STAGE = WEB / "stage"
DIST = WEB / "dist"
REQUIREMENTS = ["numpy", "scipy", "matplotlib", "bokeh", "panel", "panel-material-ui==0.16.5"]  # pin: the newest panel-material-ui needs a newer panel/bokeh than Pyodide ships
APP_MODULES = ["main.py", "explain.py", "theme.py", "uikit.py", "explore.py", "explore_text.py", "measured.py"]


def _stage() -> None:
    if STAGE.exists():
        shutil.rmtree(STAGE)
    STAGE.mkdir(parents=True)
    shutil.copy2(WEB / "app.py", STAGE / "app.py")
    for name in APP_MODULES:
        shutil.copy2(ROOT / "app" / name, STAGE / name)
    data = ROOT / "app" / "data"
    if data.is_dir():
        shutil.copytree(data, STAGE / "data")
    _stage_measured()
    pkg = STAGE / "xray_scattering"
    pkg.mkdir()
    shutil.copy2(ROOT / "src" / "xray_scattering" / "__init__.py", pkg / "__init__.py")
    sim_src = ROOT / "src" / "xray_scattering" / "sim"
    data_dst = pkg / "data"
    data_dst.mkdir()
    for py in (ROOT / "src" / "xray_scattering" / "data").glob("*.py"):
        shutil.copy2(py, data_dst / py.name)
    sim_dst = pkg / "sim"
    sim_dst.mkdir()
    for py in sim_src.glob("*.py"):
        shutil.copy2(py, sim_dst / py.name)


def _stage_measured() -> None:
    """Bundle the git-ignored measured data (XSACT maps as .npz, X'Pert CSVs) for the Measured tab."""
    raw = ROOT / "data" / "experimental"
    maps, xpert = raw / "xsact_pd_cumn_2026-11", raw / "xpert_fepd_2026-11"
    if os.environ.get("XRAY_NO_MEASURED") or not maps.is_dir():
        print("no measured data (or XRAY_NO_MEASURED set); building without the Measured tab", flush=True)
        return
    sys.path.insert(0, str(ROOT / "src"))
    from xray_scattering.data.xsact import list_qmaps, load_qmap, save_qmap_npz

    out = STAGE / "data" / "measured"
    out.mkdir(parents=True, exist_ok=True)
    for r in list_qmaps(maps):
        save_qmap_npz(load_qmap(r["path"]), out / (r["path"].stem + ".npz"))
    for csv in xpert.glob("*.csv") if xpert.is_dir() else []:
        shutil.copy2(csv, out / csv.name)


def _resource_args() -> list[str]:
    files = [
        *(STAGE / name for name in APP_MODULES),
        *sorted(p for p in (STAGE / "data").glob("*") if p.is_file()),
        *sorted((STAGE / "data" / "measured").glob("*")),
        STAGE / "xray_scattering" / "__init__.py",
        *sorted((STAGE / "xray_scattering" / "sim").glob("*.py")),
        *sorted((STAGE / "xray_scattering" / "data").glob("*.py")),
    ]
    return [str(p) for p in files]


def main() -> int:
    _stage()
    if DIST.exists():
        shutil.rmtree(DIST)
    DIST.mkdir(parents=True)
    cmd = [
        sys.executable,
        "-m",
        "panel",
        "convert",
        str(STAGE / "app.py"),
        "--to",
        "pyodide-worker",
        "--out",
        str(DIST),
        "--title",
        "X-ray scattering toy",
        "--requirements",
        *REQUIREMENTS,
        "--resources",
        *_resource_args(),
        "--disable-http-patch",
    ]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, cwd=str(STAGE))
    app_html = DIST / "app.html"
    if app_html.is_file():
        shutil.copy2(app_html, DIST / "index.html")
    headers = WEB / "_headers"
    if headers.is_file():
        shutil.copy2(headers, DIST / "_headers")
    print(f"Wrote static app to {DIST}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
