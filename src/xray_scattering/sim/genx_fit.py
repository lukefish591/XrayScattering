"""Fitted GenX models imported into BornAgain (snapshots from tools/genx_export.py).

A snapshot (data/genx/*.json, format genx-fit/1) holds the stack GenX resolved
from its model script: layers top-down with delta/beta at the fit's wavelength,
the total interface width sigma = sqrt(sigma_r^2 + sigma_i^2), the interdiffusion
part sigma_i and the roughness part sigma_r, plus the interdiff lateral
parameters h, eta_x, eta_z, and every dataset with GenX's instrument settings.

Mapping to BornAgain (as in GenX's own models/interdiff_ba.py):
  each layer's sigma is its top interface; SelfAffineFractalModel(sigma, h, eta_x)
  and CommonDepthCrosscorrelation(eta_z) are interdiff's h, eta_x, eta_z.
BornAgain has one sigma per interface. GenX's interdiffusion damps the specular
but scatters no diffuse, so "total" (the default, matches the specular) and
"roughness" (sigma_r only, closer for the diffuse) are both offered.

Instrument (copied from GenX's interdiff.Specular / OffSpecular):
  specular: I0 * R * footprint, Gaussian-convolved with res in 2theta, + Ibkg.
  off-specular: scale * diffuse + specular peak + Ibkg, the peak being the
  specular counts times a Gaussian of width sqrt((res/2)^2 + (detres/2)^2) in
  theta. BornAgain's diffuse normalisation is not GenX's, so the diffuse scale
  is fitted to the data (median log ratio away from the specular ridge).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, replace
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import erf

from . import bornagain_fesi as _fesi

FORMAT = "genx-fit/1"
FITS_DIR = Path(__file__).resolve().parents[3] / "data" / "genx"
SIGMA_MODES = ("total", "roughness")


def list_fits(folder: Path | str = FITS_DIR) -> dict[str, str]:
    """{label: path} of the snapshots in folder, newest first."""
    files = sorted(Path(folder).glob("*.json"), key=lambda f: f.stat().st_mtime, reverse=True)
    out = {}
    for f in files:
        try:
            snap = load_fit(str(f), f.stat().st_mtime)
        except (OSError, ValueError, KeyError):
            continue
        out[f"{f.stem} ({snap['source']})"] = str(f)
    return out


@lru_cache(maxsize=16)
def load_fit(path: str, mtime: float = 0.0) -> dict:
    """Read a snapshot. mtime is only a cache key, so an overwritten file is re-read."""
    snap = json.loads(Path(path).read_text())
    if snap.get("format") != FORMAT:
        raise ValueError(f"{path}: not a {FORMAT} snapshot")
    return snap


def fit(path: str) -> dict:
    return load_fit(path, Path(path).stat().st_mtime)


@dataclass(frozen=True)
class GenXFitParams:
    file: str
    hurst: float
    eta_x: float  # Å
    eta_z: float  # Å
    sigma_mode: str = "roughness"  # sigma used for the diffuse; specular always uses the total
    sigma_scale: float = 1.0

    @classmethod
    def from_file(cls, path: str, **kw) -> "GenXFitParams":
        s = fit(path)
        base = dict(
            hurst=s["hurst"] if s.get("hurst") is not None else 0.5,
            eta_x=s["eta_x"] if s.get("eta_x") is not None else 1000.0,
            eta_z=s["eta_z"] if s.get("eta_z") is not None else 1e5,
        )
        return cls(file=path, **{**base, **kw})

    def fitted(self) -> "GenXFitParams":
        """Same file and sigma mode, lateral parameters and scale back to the fit."""
        return GenXFitParams.from_file(self.file, sigma_mode=self.sigma_mode)

    @property
    def snapshot(self) -> dict:
        return fit(self.file)

    @property
    def wavelength(self) -> float:
        return float(self.snapshot["wavelength"])

    def _layer(self, l: dict) -> dict:
        sig = l["sigma"] if self.sigma_mode == "total" else l["sigma_r"]
        return dict(name=l["name"], d=l["d"], delta=l["delta"], beta=l["beta"],
                    sigma=sig * self.sigma_scale, color=tuple(l["color"]))

    def layers(self) -> list[dict]:
        return [self._layer(l) for l in self.snapshot["layers"]]

    def substrate_layer(self) -> dict:
        return self._layer(self.snapshot["substrate"])

    def crosscorr_nm(self):
        return None  # CommonDepthCrosscorrelation(eta_z), as interdiff


def stack_label(p: GenXFitParams) -> str:
    bottom_up = p.layers()[::-1]
    return " / ".join(f"{l['name']} {l['d']:.1f}" for l in bottom_up) + " Å"


# ---- GenX instrument corrections (models/lib/instrument.py) ----

def square_footprint(theta_deg, samplelen, beamw):
    f = samplelen / beamw * np.sin(np.radians(theta_deg))
    return np.minimum(f, 1.0)


def gauss_footprint(theta_deg, samplelen, beamw):
    return erf(samplelen / 2.0 / np.sqrt(2.0) / beamw * np.sin(np.radians(theta_deg)))


def footprint(theta_deg, inst: dict):
    kind = inst.get("footype", "no corr")
    if "square" in kind:
        return square_footprint(theta_deg, inst["samplelen"], inst["beamw"])
    if "gauss" in kind:
        return gauss_footprint(theta_deg, inst["samplelen"], inst["beamw"])
    return np.ones_like(np.asarray(theta_deg, dtype=float))


def convolute_fast(x, y, dx, rng=3.0):
    """GenX ConvoluteFast: Gaussian (sigma dx) on an evenly spaced x, edge-padded."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if dx <= 0 or len(x) < 3:
        return y
    step = abs(x[1] - x[0])
    kern = np.arange(-rng * dx, rng * dx + step, step)
    w = np.exp(-(kern**2) / dx**2 / 2)
    pad = len(kern)
    yy = np.r_[np.full(pad, y[0]), y, np.full(pad, y[-1])]
    return np.convolve(yy, w / w.sum(), mode="same")[pad:-pad]


# ---- BornAgain on the data's axes ----

def _sim_specular_r(p: GenXFitParams, theta_deg) -> np.ndarray:
    ba = _fesi._ba()
    theta = np.asarray(theta_deg, float)
    ok = theta > 0
    out = np.zeros_like(theta)
    if ok.any():
        scan = ba.AlphaScan([float(t) for t in np.radians(theta[ok])])
        scan.setWavelength(p.wavelength * ba.angstrom)
        r = ba.SpecularSimulation(scan, _fesi.build_sample(p)).simulate()
        out[ok] = np.asarray(r.npArray() if hasattr(r, "npArray") else r.intensities(), float).ravel()
    return out


def specular_counts(p: GenXFitParams, ds: dict) -> np.ndarray:
    """BornAgain specular in GenX's counts on the dataset's points (Ibkg as recorded)."""
    inst = ds["instrument"]
    return _specular_counts(p, np.asarray(ds["two_theta"], float), inst) + inst.get("Ibkg", 0.0)


def _specular_counts(p, tth, inst):
    # Specular always uses the total width: interdiffusion damps it like roughness (GenX Parratt).
    r = _sim_specular_r(replace(p, sigma_mode="total"), tth / 2.0) * inst["I0"] * footprint(tth / 2.0, inst)
    if inst.get("restype", "").startswith("fast conv") or inst.get("restype") == "full conv and varying res.":
        r = convolute_fast(tth, r, inst.get("res", 0.0), inst.get("resintrange", 2.0))
    return r


def _sim_diffuse(p: GenXFitParams, ai_deg, af_deg, n_af: int = 300):
    """BornAgain off-specular I(ai, af) on the scan's (ai, af) pairs.

    One OffspecSimulation with the scan's incident angles and a fine af detector,
    then each row is read at its af. The bins at af = ai are dropped (BornAgain
    puts its own specular there) and filled by interpolation along af.
    """
    ba = _fesi._ba()
    ai = np.asarray(ai_deg, float)
    af = np.asarray(af_deg, float)
    keep = (ai > 0) & (af > 0)
    out = np.zeros_like(ai)
    if not keep.any():
        return out
    lo, hi = max(1e-3, af[keep].min() - 0.05), af[keep].max() + 0.05
    uai, inv = np.unique(ai[keep], return_inverse=True)
    scan = ba.AlphaScan([float(t) for t in np.radians(uai)])
    scan.setWavelength(p.wavelength * ba.angstrom)
    scan.setIntensity(1.0)
    det = ba.OffspecDetector(n_af, lo * ba.deg, hi * ba.deg, -1 * ba.deg, 1 * ba.deg)
    r = ba.OffspecSimulation(scan, _fesi.build_sample(p), det).simulate()
    grid = np.asarray(r.npArray() if hasattr(r, "npArray") else r.intensities(), float)
    grid = grid.reshape(n_af, len(uai))  # rows af, cols ai
    af_axis = np.degrees(np.asarray(r.yCenters(), float))
    bin_w = af_axis[1] - af_axis[0]
    rows = np.empty(int(keep.sum()))
    for k, (col, a_f) in enumerate(zip(inv, af[keep])):
        line = grid[:, col]
        mask = np.abs(af_axis - uai[col]) > 1.5 * bin_w
        rows[k] = np.interp(a_f, af_axis[mask], line[mask]) if mask.sum() > 1 else 0.0
    out[keep] = rows
    return out


def has_data(ds: dict) -> bool:
    """False for GenX simulation-only datasets (no positive measured points)."""
    return bool(np.any(np.asarray(ds["y"], float) > 0))


def _diffuse_on_scan(p, ai, af, n_af, max_points):
    """Diffuse along the scan, simulated on at most max_points of it and log-interpolated."""
    n = len(ai)
    if n <= max_points:
        return _sim_diffuse(p, ai, af, n_af)
    idx = np.unique(np.linspace(0, n - 1, max_points).round().astype(int))
    sub = _sim_diffuse(p, ai[idx], af[idx], n_af)
    pos = sub > 0
    if pos.sum() < 2:
        return np.zeros(n)
    out = np.exp(np.interp(np.arange(n), idx[pos], np.log(sub[pos])))
    out[(ai <= 0) | (af <= 0)] = 0.0
    return out


def offspec_counts(p: GenXFitParams, ds: dict, n_af: int = 200, max_points: int = 90):
    """(BornAgain counts on the scan, diffuse scale, what the scale was fitted to).

    The diffuse scale is fitted to the measured data, or to GenX's simulation for
    a simulation-only dataset.
    """
    inst = ds["instrument"]
    tth = np.asarray(ds["two_theta"], float)
    th = np.asarray(ds["theta"], float)
    ai, af = th, tth - th
    diffuse = _diffuse_on_scan(p, ai, af, n_af, max_points) * footprint(ai, inst)

    res, detres = inst.get("res", 0.0), inst.get("detres", 0.0)
    spec = _specular_counts(p, 2 * ai, {**inst, "restype": "no conv"})
    width = np.sqrt((res / 2) ** 2 + (detres / 2) ** 2)
    peak = spec * np.exp(-0.5 * (tth / 2.0 - th) ** 2 / width**2) if width > 0 else 0.0
    if "fast conv" in inst.get("restype", "") and res > 0 and len(th) > 2:
        diffuse = convolute_fast(th, diffuse, res / 2.0, inst.get("resintrange", 2.0))
    bkg = inst.get("Ibkg", 0.0)

    target = "data" if has_data(ds) else "GenX"
    y = np.asarray(ds["y"] if target == "data" else (ds.get("y_sim") or ds["y"]), float)
    away = (np.abs(tth / 2.0 - th) > 3 * max(width, 1e-3)) & (diffuse > 0) & (y > bkg * 1.5)
    if away.sum() >= 3:
        scale = float(np.exp(np.median(np.log((y[away] - bkg) / diffuse[away]))))
    else:
        scale, target = 1.0, "none"
    return scale * diffuse + peak + bkg, scale, target


def log_fom(y, model) -> float:
    """Mean |log10 y - log10 model| over positive points (GenX's 'log' FOM, unnormalised by p)."""
    y, m = np.asarray(y, float), np.asarray(model, float)
    ok = (y > 0) & (m > 0)
    return float(np.mean(np.abs(np.log10(y[ok]) - np.log10(m[ok])))) if ok.any() else float("nan")


def with_mode(p: GenXFitParams, mode: str) -> GenXFitParams:
    return replace(p, sigma_mode=mode)
