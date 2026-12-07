"""Flat area detector → exit angles → (q_x, q_y, q_z, q_∥), exact geometry.

Lab frame: x along the incident beam, y horizontal (columns increase with y),
z up. The detector is flat, its normal points back at the sample along the
detector arm, which is raised by ``arm_deg`` about the y axis (0 = normal to
the direct beam). ``beam_col, beam_row`` is where the arm axis meets the
detector; with ``arm_deg = 0`` that is the direct beam with the sample out.
Rows increase downward, as on a Pilatus image.

Sample frame: the surface is tilted up by alpha_i about y, so the incident
wavevector is k_i = k (cos a_i, 0, -sin a_i). For a unit exit direction û in
the sample frame,

    alpha_f   = asin(û_z)                 (exit angle above the surface)
    2theta_f  = atan2(û_y, û_x)           (in-plane angle out of the plane of incidence)
    q_x = k (cos a_f cos 2θ_f - cos a_i)
    q_y = k  cos a_f sin 2θ_f
    q_z = k (sin a_f + sin a_i)

Every pixel's α_f depends on its row *and* column (the in-plane distance
√(L² + Δx²) grows off-centre), and q_x depends on both angles, so detector rows
are not lines of constant q_z and columns are not lines of constant q_∥.
Vacuum values: refraction is only in ``qz_in_sample``.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from xray_scattering.sim.gisaxs import kz_medium

HC_KEV_A = 12.398419843  # λ(Å) = hc / E(keV)

PRESETS = {
    "Pilatus 300K": dict(n_cols=487, n_rows=619, pixel_mm=0.172),
    "Pilatus 100K": dict(n_cols=487, n_rows=195, pixel_mm=0.172),
}


@dataclass(frozen=True)
class DetectorGeometry:
    energy_keV: float = 8.0
    distance_mm: float = 1527.0
    alpha_i_deg: float = 0.5
    beam_col: float = 40.0
    beam_row: float = 605.0
    arm_deg: float = 0.0
    pixel_mm: float = 0.172
    n_cols: int = 487
    n_rows: int = 619

    @property
    def wavelength(self) -> float:
        return HC_KEV_A / self.energy_keV

    @property
    def k(self) -> float:
        return 2 * np.pi / self.wavelength

    @property
    def alpha_i(self) -> float:
        return np.radians(self.alpha_i_deg)

    def with_preset(self, name: str) -> "DetectorGeometry":
        return replace(self, **PRESETS[name])


def _grid(g: DetectorGeometry, cols=None, rows=None):
    """Broadcastable (cols, rows); default is the full frame as (n_rows, n_cols)."""
    if cols is None and rows is None:
        rows, cols = np.mgrid[0 : g.n_rows, 0 : g.n_cols]
    return np.asarray(cols, dtype=float), np.asarray(rows, dtype=float)


def exit_direction(g: DetectorGeometry, cols=None, rows=None):
    """Unit exit vector (ux, uy, uz) in the sample frame for each pixel centre."""
    c, r = _grid(g, cols, rows)
    L, p = g.distance_mm, g.pixel_mm
    gam = np.radians(g.arm_deg)
    h = (c - g.beam_col) * p  # along y
    v = (g.beam_row - r) * p  # up the detector face
    # lab position: L n + h ŷ + v u_v, n = (cos γ, 0, sin γ), u_v = (-sin γ, 0, cos γ)
    X = L * np.cos(gam) - v * np.sin(gam)
    Y = h
    Z = L * np.sin(gam) + v * np.cos(gam)
    norm = np.sqrt(X**2 + Y**2 + Z**2)
    X, Y, Z = X / norm, Y / norm, Z / norm
    a = g.alpha_i
    # lab → sample: rotate by -alpha_i about y (the surface is tilted up by alpha_i)
    ux = X * np.cos(a) + Z * np.sin(a)
    uz = -X * np.sin(a) + Z * np.cos(a)
    return ux, Y, uz


def pixel_angles(g: DetectorGeometry, cols=None, rows=None):
    """(alpha_f, two_theta_f) in radians."""
    ux, uy, uz = exit_direction(g, cols, rows)
    return np.arcsin(np.clip(uz, -1, 1)), np.arctan2(uy, ux)


def pixel_q(g: DetectorGeometry, cols=None, rows=None):
    """(q_x, q_y, q_z, q_∥) in 1/Å, vacuum (no refraction)."""
    ux, uy, uz = exit_direction(g, cols, rows)
    k, a = g.k, g.alpha_i
    qx = k * (ux - np.cos(a))
    qy = k * uy
    qz = k * (uz + np.sin(a))
    return qx, qy, qz, np.hypot(qx, qy)


def small_angle_q(g: DetectorGeometry, cols=None, rows=None):
    """Linearised (q_x, q_y, q_z): what the "rectangular grid" picture assumes.

    q_z ≈ k (α_i + α_f) and q_y ≈ k 2θ_f depend on one angle each; q_x is
    second order, ≈ k (α_i² − α_f² − (2θ_f)²) / 2.
    """
    af, tt = pixel_angles(g, cols, rows)
    k, a = g.k, g.alpha_i
    return k * (a**2 - af**2 - tt**2) / 2, k * tt, k * (a + af)


def qz_in_sample(g: DetectorGeometry, delta: float, beta: float = 0.0, cols=None, rows=None):
    """Real part of q_z1 = k_z1(α_i) + k_z1(α_f) inside the sample (refraction)."""
    af, _ = pixel_angles(g, cols, rows)
    n = 1 - delta + 1j * beta
    return np.real(kz_medium(g.alpha_i, n, g.k) + kz_medium(af, n, g.k))


def elevation_row(g: DetectorGeometry, elevation_rad):
    """Row (on the arm-axis column) seen at a lab elevation angle above the direct beam."""
    gam = np.radians(g.arm_deg)
    return g.beam_row - g.distance_mm * np.tan(np.asarray(elevation_rad) - gam) / g.pixel_mm


def special_rows(g: DetectorGeometry, alpha_c: float | None = None) -> dict[str, float]:
    """Rows on the beam column: direct beam, horizon (α_f = 0), Yoneda (α_f = α_c), specular."""
    a = g.alpha_i
    out = {
        "direct beam": float(elevation_row(g, 0.0)),
        "horizon": float(elevation_row(g, a)),
        "specular": float(elevation_row(g, 2 * a)),
    }
    if alpha_c is not None:
        out["Yoneda"] = float(elevation_row(g, a + alpha_c))
    return out


def distance_from_specular(beam_row: float, spec_row: float, alpha_i_deg: float, pixel_mm: float = 0.172):
    """Sample–detector distance (mm) implied by the specular spot, arm at 0."""
    return (beam_row - spec_row) * pixel_mm / np.tan(2 * np.radians(alpha_i_deg))


def remap_to_q(img, g: DetectorGeometry, x_edges, qz_edges, x: str = "qpar"):
    """Bin a frame onto a regular (x, q_z) grid, x = "qpar" or "qy".

    Returns (summed counts, pixels per bin); summed counts conserve every
    pixel that lands inside the edges. Divide for a per-pixel mean.
    """
    qx, qy, qz, qpar = pixel_q(g)
    xs = qpar if x == "qpar" else qy
    img = np.asarray(img, dtype=float)
    ok = np.isfinite(img)
    S, _, _ = np.histogram2d(qz[ok], xs[ok], bins=[qz_edges, x_edges], weights=img[ok])
    N, _, _ = np.histogram2d(qz[ok], xs[ok], bins=[qz_edges, x_edges])
    return S, N


def synthetic_frame(
    g: DetectorGeometry,
    delta: float = 2.45e-5,
    beta: float = 6e-7,
    sigma: float = 6.0,
    xi: float = 150.0,
    q_peak: float = 0.027,
    flux: float = 60.0,
    beamstop: tuple[float, float] | None = (28.0, 50.0),
    seed: int = 0,
):
    """TOY frame, not data: direct beam, specular, Yoneda-modulated diffuse lobe.

    Diffuse ∝ |t(α_i)|² |t(α_f)|² e^{−q_z²σ²} S(q_∥), with S a Lorentzian of
    width 1/ξ centred at q_peak (a lateral correlation peak) plus one at 0.
    """
    rng = np.random.default_rng(seed)
    af, tt = pixel_angles(g)
    qx, qy, qz, qpar = pixel_q(g)
    n = 1 - delta + 1j * beta
    k = g.k

    def t2(al):
        al = np.asarray(al, dtype=float)
        kz0 = k * np.sin(al)
        return np.abs(2 * kz0 / (kz0 + kz_medium(al, n, k) + 1e-30)) ** 2

    S = 1 / (1 + (xi * (qpar - q_peak)) ** 2) + 0.3 / (1 + (2 * xi * qpar) ** 2)
    qz_spec = 2 * k * np.sin(g.alpha_i)
    falloff = (qz_spec / np.maximum(qz, 1e-4)) ** 4  # Born-like 1/q_z^4, normalised at the specular
    I = flux * t2(g.alpha_i) * np.where(af > 0, t2(af), 0.0) * np.exp(-(qz**2) * sigma**2) * falloff * S
    rows, cols = np.mgrid[0 : g.n_rows, 0 : g.n_cols]
    for name, amp in (("direct beam", 3e4), ("specular", 2e4)):
        r0 = special_rows(g)[name]
        I = I + amp * np.exp(-(((cols - g.beam_col) / 7.0) ** 2 + ((rows - r0) / 5.0) ** 2) / 2)
    I = rng.poisson(I + 0.3).astype(float)
    if beamstop is not None:
        I[:, int(beamstop[0]) : int(beamstop[1]) + 1] *= 1e-3
    return I
