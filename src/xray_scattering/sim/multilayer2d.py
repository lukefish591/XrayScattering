"""Scattering from 1D interfaces in the (x, z) plane: one line, then a multilayer.

Kinematic (Born) amplitude for interfaces z = z0_k + h_k(x) with density
step drho_k across interface k (density above minus below):

    A(q_x, q_z) = sum_k drho_k / (i q_z) * int dx exp(i q_z (z0_k + h_k(x)) - i q_x x)

Averaged over realisations, |<A>|^2 is the specular (coherent) part, sitting
at q_x = 0, and <|A|^2> - |<A>|^2 is the diffuse part. For one interface and
small q_z sigma the diffuse part is exp(-q_z^2 sigma^2) P(q_x): diffuse
scattering measures the roughness spectrum. In a multilayer, interfaces that
replicate each other add in phase at q_z = 2 pi n / d: the diffuse Bragg sheets
of Salditt et al. (1996), Eq. (1)-(3).

Specular reflectivity is also computed with the Parratt recursion and
Nevot-Croce roughness (`parratt`), which includes refraction, total external
reflection and multiple reflections that the Born sum leaves out.
"""

from __future__ import annotations

import numpy as np

WAVELENGTH = 1.5406  # Å, Cu K-alpha1 (Salditt's reflectivity)
K0 = 2 * np.pi / WAVELENGTH


def q_c(delta: float, k0: float = K0) -> float:
    """Critical wavevector q_c = 2 k sin(alpha_c), alpha_c = sqrt(2 delta)."""
    return 2 * k0 * np.sqrt(2 * delta)


def fresnel_born(qz, delta: float):
    """Born limit of Fresnel reflectivity, (q_c / 2 q_z)^4."""
    return (q_c(delta) / (2 * np.asarray(qz, dtype=float))) ** 4


def in_plane_limit(qz, k0: float = K0):
    """|q_x| reachable in the plane of incidence with both angles above the surface.

    q_x = k (cos af - cos ai) ~ q_z (ai - af) / 2 with 0 < ai, af < q_z / k,
    so |q_x| < q_z^2 / (2 k). Salditt measured out of the plane (q_y) to get past it.
    """
    qz = np.asarray(qz, dtype=float)
    return qz**2 / (2 * k0)


def _amplitudes(z_list, drho, qz, dx, absorb: float = 0.0):
    """F[r, iz, x-freq]: sum_k drho_k exp(i qz z_k(x)) e^{-absorb depth}, FFT over x.

    z_list: [K, R, N] absolute interface heights (top = largest). Returns FFT
    without the 1/(i qz) factor, scaled by dx.
    """
    z = np.asarray(z_list, dtype=float)
    K, R, N = z.shape
    top = z.mean(axis=(1, 2)).max()
    depth = top - z.mean(axis=(1, 2))  # [K]
    att = np.exp(-absorb * depth)
    w = (np.asarray(drho, dtype=float) * att)[:, None, None]
    F = np.empty((R, len(qz), N), dtype=complex)
    for i, q in enumerate(qz):
        F[:, i, :] = np.fft.fft((w * np.exp(1j * q * z)).sum(axis=0), axis=-1) * dx
    return F


def born_map(z_list, drho, qz, dx, absorb: float = 0.0):
    """Coherent and diffuse Born intensity on the FFT q_x grid.

    Returns qx (fftshifted), qz, I_spec[qz] (coherent power at q_x = 0, per
    length), I_diff[qz, qx] (incoherent, per length). Both include 1/q_z^2.
    """
    qz = np.asarray(qz, dtype=float)
    z = np.asarray(z_list, dtype=float)
    N = z.shape[-1]
    L = N * dx
    F = _amplitudes(z, drho, qz, dx, absorb)
    mean = F.mean(axis=0)
    coh = np.abs(mean) ** 2 / L
    diff = (np.abs(F) ** 2).mean(axis=0) / L - coh
    if F.shape[0] > 1:  # unbiased: remove the finite-sample share of <|A|^2> in |<A>|^2
        R = F.shape[0]
        diff = diff * R / (R - 1)
    qx = np.fft.fftshift(2 * np.pi * np.fft.fftfreq(N, d=dx))
    diff = np.fft.fftshift(diff, axes=-1) / qz[:, None] ** 2
    I_spec = coh[:, 0] / qz**2
    return qx, qz, I_spec, np.maximum(diff, 0.0)


def specular_ratio(z_list, drho, qz, dx):
    """|<A(0, q_z)>|^2 / |A_flat|^2: roughness damping of the specular beam from the sim."""
    z = np.asarray(z_list, dtype=float)
    flat = z.mean(axis=(1, 2))[:, None, None] * np.ones_like(z)
    F = _amplitudes(z, drho, qz, dx)[:, :, 0].mean(axis=0)
    F0 = _amplitudes(flat[:, :1, :], drho, qz, dx)[:, :, 0].mean(axis=0)
    return np.abs(F) ** 2 / np.maximum(np.abs(F0) ** 2, 1e-300)


# --- multilayer analysis ---------------------------------------------------------


def sheet_fwhm(qz, I_col, q_center: float, half_window: float):
    """FWHM of the peak near q_center in one q_z cut, above the local minimum."""
    m = (qz > q_center - half_window) & (qz < q_center + half_window)
    if m.sum() < 5:
        return float("nan")
    q, y = qz[m], I_col[m]
    base = float(min(y[0], y[-1], y.min()))
    i = int(np.argmax(y))
    peak = y[i] - base
    if peak <= 0:
        return float("nan")
    half = base + peak / 2
    lo = i
    while lo > 0 and y[lo] > half:
        lo -= 1
    hi = i
    while hi < len(y) - 1 and y[hi] > half:
        hi += 1
    if lo == 0 or hi == len(y) - 1:
        return float("nan")

    def cross(a, b):
        return q[a] + (half - y[a]) * (q[b] - q[a]) / (y[b] - y[a])

    return float(cross(hi - 1, hi) - cross(lo, lo + 1))


def sheet_widths(qx, qz, I_diff, period: float, order: int = 2):
    """FWHM in q_z of Bragg sheet `order` for each q_x > 0."""
    qc = 2 * np.pi * order / period
    win = np.pi / period
    pos = qx > 0
    fw = np.array([sheet_fwhm(qz, I_diff[:, j], qc, win) for j in np.nonzero(pos)[0]])
    return qx[pos], fw


def zone_integral(qx, qz, I_diff, period: float, order: int = 2):
    """Integrate the diffuse intensity over one Brillouin zone 2 pi / d around a sheet.

    Cross terms (i != j) oscillate and cancel; the result follows the average
    self-correlation spectrum (Salditt Sec. V, the "integration method").
    """
    lo, hi = (2 * order - 1) * np.pi / period, (2 * order + 1) * np.pi / period
    m = (qz >= lo) & (qz <= hi)
    pos = qx > 0
    return qx[pos], np.trapezoid(I_diff[m][:, pos], qz[m], axis=0)


# --- Parratt specular ------------------------------------------------------------


def parratt(qz, layers, substrate, k0: float = K0):
    """Specular reflectivity with Nevot-Croce roughness.

    layers: list of dicts from the top down with d (Å), delta, beta, sigma (Å,
    the interface on top of that layer). substrate: dict with delta, beta, sigma.
    """
    qz = np.asarray(qz, dtype=float)
    kz0 = qz / 2
    n2 = [1.0 + 0j] + [1 - 2 * (l["delta"] - 1j * l["beta"]) for l in layers]
    n2.append(1 - 2 * (substrate["delta"] - 1j * substrate["beta"]))
    sig = [l["sigma"] for l in layers] + [substrate["sigma"]]
    d = [0.0] + [l["d"] for l in layers] + [0.0]
    kz = [np.sqrt(kz0**2 - k0**2 * (1 - n) + 0j) for n in n2]
    kz = [np.where(k.imag < 0, -k, k) for k in kz]
    R = np.zeros_like(kz0, dtype=complex)
    for j in range(len(n2) - 2, -1, -1):
        a, b = kz[j], kz[j + 1]
        r = (a - b) / (a + b) * np.exp(-2 * a * b * sig[j] ** 2)
        ph = np.exp(2j * b * d[j + 1])
        R = (r + R * ph) / (1 + r * R * ph)
    return np.abs(R) ** 2
