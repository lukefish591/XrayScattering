"""PANalytical X'Pert Pro scans exported as CSV (Data Collector "[Measurement conditions]" format).

The file has a header of ``key,value`` lines, then ``[Scan points]``, a column
line ``Angle,Intensity`` and one point per line. Intensity is counts per step
(the attenuator correction is already applied by Data Collector); ``Time per
step`` in the header gives the counting time, so ``rate`` is counts per second
and its error is sqrt(counts) / time.

``Angle`` is 2theta for a 2Theta-Omega scan and omega for an Omega (rocking)
scan; a rocking scan's fixed detector angle is the header's ``2Theta``.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class XpertScan:
    path: Path
    sample: str
    scan_axis: str          # "2Theta-Omega" or "Omega"
    wavelength: float       # Å, K-alpha1
    time_per_step: float    # s
    two_theta: float | None  # detector angle of a rocking scan (deg), else None
    omega_offset: float     # deg, omega - 2theta/2 of a 2Theta-Omega scan
    angle: np.ndarray       # deg, 2theta or omega
    counts: np.ndarray      # counts per step
    header: dict = field(repr=False, default_factory=dict)

    @property
    def is_rocking(self) -> bool:
        return self.scan_axis == "Omega"

    @property
    def rate(self) -> np.ndarray:
        return self.counts / self.time_per_step

    @property
    def rate_err(self) -> np.ndarray:
        return np.sqrt(np.maximum(self.counts, 1.0)) / self.time_per_step


def _num(s: str) -> float:
    return float(s.strip().split()[0])


def read_xpert_csv(path) -> XpertScan:
    path = Path(path)
    header: dict[str, list[str]] = {}
    angle, counts = [], []
    with path.open(newline="", encoding="utf-8", errors="replace") as fh:
        rows = csv.reader(fh)
        in_points = False
        for row in rows:
            if not row or not row[0].strip():
                continue
            key = row[0].strip()
            if key == "[Scan points]":
                in_points = True
                next(rows)  # "Angle,Intensity"
                continue
            if in_points:
                angle.append(float(row[0]))
                counts.append(float(row[1]))
            elif not key.startswith("["):
                header[key] = [c.strip() for c in row[1:]]

    def get(key, default=None):
        v = header.get(key)
        return v[0] if v else default

    axis = get("Scan axis", "")
    tth = get("2Theta")
    return XpertScan(
        path=path,
        sample=get("Sample identification", "") or "",
        scan_axis=axis,
        wavelength=_num(get("K-Alpha1 wavelength")),
        time_per_step=_num(get("Time per step")),
        two_theta=_num(tth) if (axis == "Omega" and tth) else None,
        omega_offset=_num(get("Omega offset", "0")),
        angle=np.asarray(angle, dtype=float),
        counts=np.asarray(counts, dtype=float),
        header=header,
    )


def true_specular(spec: XpertScan, offspec: XpertScan) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Specular minus longitudinal diffuse, as count rates on the specular 2theta grid.

    The offset scan samples the diffuse just beside the specular ridge; at each
    2theta it is what the detector would see there without the specular, so the
    difference is the specular reflectivity alone.
    """
    if spec.scan_axis != "2Theta-Omega" or offspec.scan_axis != "2Theta-Omega":
        raise ValueError("both scans must be 2Theta-Omega")
    off = np.interp(spec.angle, offspec.angle, offspec.rate)
    off_err = np.interp(spec.angle, offspec.angle, offspec.rate_err)
    y = spec.rate - off
    err = np.hypot(spec.rate_err, off_err)
    return spec.angle.copy(), y, err
