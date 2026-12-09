"""XSACT wedge-corrected GISAXS maps (.edf): signed Q_xy (columns) against Q_z (rows).

XSACT (Xenocs) turns each Pilatus frame into a regular (Q_xy, Q_z) grid in the
sample frame: pixel -> lab q -> rotate by the incidence angle -> 2D histogram,
after dividing each pixel by cos^3 of its angle to the detector normal (solid
angle). Q_xy = sign(q_x) sqrt(q_x^2 + q_y^2). Bins no pixel fell in are NaN
(the wedge, the beamstop, detector gaps). Axes are in Å^-1; ``xAxisMin`` and
``xAxisMax`` are bin centres. Row 0 is the top of the map (largest Q_z).

The header keeps the instrument geometry only in the ``*_init_value`` fields:
``PSize_1``, ``SampleDistance`` and ``Center_1/2`` themselves were rewritten
into the q-map's own units and must not be used. Omega is the nominal grazing
angle (degrees).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HC_KEV_A = 12.398419843


@dataclass(frozen=True)
class QMap:
    path: Path
    sample: str             # "Pd" or "CuMn"
    beam: str               # "large" or "small"
    omega_deg: float        # nominal incidence angle
    I: np.ndarray           # (n_qz, n_qxy), row 0 = largest Q_z, NaN where empty
    qxy: np.ndarray         # (n_qxy,) Å^-1, increasing
    qz: np.ndarray          # (n_qz,) Å^-1, decreasing (row order)
    wavelength: float       # Å
    exposure_s: float
    flux: float             # TransmittedFlux (counts/s through the sample)
    distance_mm: float
    pixel_mm: float
    beam_col: float         # direct-beam pixel (Center_1, Center_2) on the raw frame
    beam_row: float
    header: dict = field(repr=False, default_factory=dict)

    @property
    def k(self) -> float:
        return 2 * np.pi / self.wavelength

    @property
    def energy_keV(self) -> float:
        return HC_KEV_A / self.wavelength

    def normalised(self, mode: str = "per_s") -> np.ndarray:
        """I per second ("per_s", the default) or per second per TransmittedFlux ("per_flux").

        In grazing incidence the sample shadows part of the beam the flux monitor
        sees, so TransmittedFlux changes 2-3x with omega and between samples at the
        same slits. Dividing by it does not bring the large- and small-beam maps
        together (docs/context/2026-11_xsact_pd_cumn.md), so per second is the default.
        """
        if mode == "per_s":
            return self.I / self.exposure_s
        if mode == "per_flux":
            return self.I / (self.exposure_s * self.flux)
        raise ValueError(f"unknown normalisation {mode!r}")

    @property
    def extent(self) -> tuple[float, float, float, float]:
        """(left, right, bottom, top) bin edges, for imshow(origin='upper')."""
        dx, dz = self.qxy[1] - self.qxy[0], self.qz[0] - self.qz[1]
        return (self.qxy[0] - dx / 2, self.qxy[-1] + dx / 2, self.qz[-1] - dz / 2, self.qz[0] + dz / 2)

    @property
    def label(self) -> str:
        return f"{self.sample}, {self.beam} beam, ω = {self.omega_deg:g}°"


_NAME = re.compile(r"^(?P<sample>[A-Za-z]+)_(?P<rep>rep_)?SAXS_(?P<a>\d+)p(?P<b>\d+)")


def parse_name(path) -> tuple[str, str, float]:
    """``Pd_rep_SAXS_0p3_wedge_corr.edf`` -> ("Pd", "small", 0.3). "rep" files are the small beam."""
    m = _NAME.match(Path(path).name)
    if not m:
        raise ValueError(f"not an XSACT map name: {Path(path).name}")
    return m["sample"], ("small" if m["rep"] else "large"), float(f"{m['a']}.{m['b']}")


def _f(h: dict, key: str) -> float:
    return float(str(h[key]).split()[0])


def load_qmap(path) -> QMap:
    import fabio

    path = Path(path)
    img = fabio.open(str(path))
    h = dict(img.header)
    I = np.array(img.data, dtype=float)
    dummy = _f(h, "Dummy") if "Dummy" in h else None
    if dummy is not None:
        I[np.isclose(I, dummy)] = np.nan
    if h.get("ImageType", "Qxy_signed_Qz") != "Qxy_signed_Qz":
        raise ValueError(f"{path.name}: expected a Qxy_signed_Qz map, got {h.get('ImageType')}")
    n_z, n_x = I.shape
    qxy = _f(h, "xAxisMin") + _f(h, "xAxisStep") * np.arange(n_x)
    qz = _f(h, "zAxisMax") - _f(h, "zAxisStep") * np.arange(n_z)
    sample, beam, omega_name = parse_name(path)
    omega = _f(h, "Omega") if "Omega" in h else omega_name
    return QMap(
        path=path, sample=sample, beam=beam, omega_deg=omega, I=I, qxy=qxy, qz=qz,
        wavelength=_f(h, "Wavelength") * 1e10,
        exposure_s=_f(h, "ExposureTime"),
        flux=_f(h, "TransmittedFlux"),
        distance_mm=_f(h, "SampleDistance_init_value") * 1e3,
        pixel_mm=_f(h, "PSize_1_init_value") * 1e3,
        beam_col=_f(h, "Center_1_init_value"),
        beam_row=_f(h, "Center_2_init_value"),
        header=h,
    )


def save_qmap_npz(q: QMap, path) -> None:
    """Compact copy of a map for the browser build (no fabio needed to read it back)."""
    import json

    np.savez_compressed(
        path, I=q.I.astype("float32"), qxy=q.qxy, qz=q.qz,
        meta=json.dumps(dict(
            name=q.path.name, sample=q.sample, beam=q.beam, omega_deg=q.omega_deg,
            wavelength=q.wavelength, exposure_s=q.exposure_s, flux=q.flux,
            distance_mm=q.distance_mm, pixel_mm=q.pixel_mm, beam_col=q.beam_col,
            beam_row=q.beam_row, header={k: str(v) for k, v in q.header.items()},
        )),
    )


def load_qmap_npz(path) -> QMap:
    import json

    z = np.load(path, allow_pickle=False)
    m = json.loads(str(z["meta"]))
    return QMap(
        path=Path(m.pop("name")), I=z["I"].astype(float), qxy=z["qxy"], qz=z["qz"],
        **{k: m[k] for k in ("sample", "beam", "omega_deg", "wavelength", "exposure_s", "flux",
                              "distance_mm", "pixel_mm", "beam_col", "beam_row", "header")},
    )


def list_qmap_bundle(folder) -> list[dict]:
    """Like ``list_qmaps`` for a folder of ``.npz`` files written by ``save_qmap_npz``."""
    rows = []
    for p in sorted(Path(folder).glob("*.npz")):
        sample, beam, omega = parse_name(p.name.replace(".npz", ".edf"))
        rows.append(dict(sample=sample, beam=beam, omega_deg=omega, path=p))
    rows.sort(key=lambda r: (r["sample"], r["beam"], r["omega_deg"]))
    return rows


def list_qmaps(folder) -> list[dict]:
    """One row per .edf under ``folder`` (recursive): sample, beam, omega, path. Sorted."""
    rows = []
    for p in sorted(Path(folder).rglob("*.edf")):
        try:
            sample, beam, omega = parse_name(p)
        except ValueError:
            continue
        rows.append(dict(sample=sample, beam=beam, omega_deg=omega, path=p))
    rows.sort(key=lambda r: (r["sample"], r["beam"], r["omega_deg"]))
    return rows


# The q-maps reach ~20 rows further below the direct beam than a 619-row Pilatus 300K
# frame allows; a 639-row frame (the raw-image PNGs are this tall) reproduces XSACT's
# axis limits to within its few-pixel detector-edge mask (tests/test_xsact.py).
FRAME_ROWS = 639
FRAME_COLS = 487


def detector_geometry(q: QMap, alpha_i_deg: float | None = None):
    """The stage-8 ``DetectorGeometry`` for this map's raw frame, from the header's init values.

    ``alpha_i_deg`` defaults to the nominal omega XSACT used; pass a calibrated
    angle to see where features really sit. Stage 8's x runs along the beam, so
    XSACT's signed Q_xy is ``sign(q_y) * q_par`` in that module's terms.
    """
    from xray_scattering.sim.detector import HC_KEV_A as _HC, DetectorGeometry

    return DetectorGeometry(
        energy_keV=_HC / q.wavelength, distance_mm=q.distance_mm,
        alpha_i_deg=q.omega_deg if alpha_i_deg is None else alpha_i_deg,
        beam_col=q.beam_col, beam_row=q.beam_row, pixel_mm=q.pixel_mm,
        n_cols=FRAME_COLS, n_rows=FRAME_ROWS,
    )
