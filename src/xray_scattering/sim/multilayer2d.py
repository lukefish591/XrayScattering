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


def sheet_widths(qx, qz, I_diff, period: float, order: int = 2, nbins: int = 30):
    """FWHM in q_z of Bragg sheet `order`, from Lorentzian fits in log-spaced q_x bins.

    An exponential cross-correlation exp(-|z_i - z_j| / xi_perp) makes each sheet a
    Lorentzian in q_z with FWHM 2 / xi_perp (plus absorption and finite size).
    Columns are averaged within each q_x bin to beat the speckle. Returns
    (q_x bin centres, FWHM); NaN where the fit fails or the sheet fills the zone.
    """
    from scipy.optimize import curve_fit

    qc = 2 * np.pi * order / period
    win = np.pi / period
    mz = (qz > qc - win) & (qz < qc + win)
    q, y_all = qz[mz], I_diff[mz]
    pos = qx > 0
    edges = np.geomspace(qx[pos].min(), qx[pos].max() * 1.0001, nbins + 1)

    def lor(x, B, A, x0, g):
        return B + A / (1 + ((x - x0) / g) ** 2)

    qb, fw = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        cols = np.nonzero(pos & (qx >= a) & (qx < b))[0]
        if not cols.size:
            continue
        y = y_all[:, cols].mean(axis=1)
        if not np.isfinite(y).all() or y.max() <= 0:
            continue
        y = y / y.max()  # O(1) values keep curve_fit's tolerances meaningful
        B0 = float(min(y[0], y[-1]))
        try:
            par, _ = curve_fit(
                lor, q, y, p0=(B0, y.max() - B0, qc, win / 4),
                bounds=([0, 0, qc - win / 2, 1e-5], [np.inf, np.inf, qc + win / 2, 4 * win]),
                maxfev=4000,
            )
            g = 2 * par[3]
            dq = q[1] - q[0]
            ok = par[1] > 0.5 * max(par[0], 1e-3) and 2 * dq < g < 1.5 * win
            fw.append(g if ok else np.nan)
        except Exception:
            fw.append(np.nan)
        qb.append(np.sqrt(a * b))
    return np.array(qb), np.array(fw)


def ensemble_sheets(z0, drho, qx, qz, xi_perp, absorb: float = 0.0):
    """Ensemble-average Bragg-sheet shape from Salditt Eq. (2)-(3), small roughness.

    S(q_x, q_z) = sum_ij drho_i drho_j e^{-i q_z (z_i - z_j)} e^{-|z_i - z_j| / xi_perp(q_x)}
    with depth attenuation e^{-absorb * depth} on each amplitude. The diffuse
    intensity is P(q_x) S e^{-q_z^2 sigma^2} / q_z^2; P only scales each q_x column,
    so the q_z shape (and the sheet width) depends on xi_perp alone.
    O(K) recursion over the interfaces, ordered by height.
    """
    z0 = np.asarray(z0, dtype=float)
    order = np.argsort(z0)
    z0, dr = z0[order], np.asarray(drho, dtype=float)[order]
    att = np.exp(-absorb * (z0.max() - z0))
    xi = np.asarray(xi_perp(np.asarray(qx, dtype=float)), dtype=float)[None, :]
    qz = np.asarray(qz, dtype=float)[:, None]
    tot = np.zeros((qz.shape[0], xi.shape[1]))
    S = np.zeros_like(tot, dtype=complex)
    u_prev = None
    for j in range(len(z0)):
        u = dr[j] * att[j] * np.exp(-1j * qz * z0[j])
        if u_prev is not None:
            S = (S + u_prev) * np.exp(-(z0[j] - z0[j - 1]) / xi)
            tot += 2 * (S * np.conj(u)).real
        tot += np.abs(u) ** 2
        u_prev = u
    return np.maximum(tot, 0.0)


def sheet_widths_smooth(qx, qz, S, period: float, order: int = 2):
    """Lorentzian FWHM of sheet `order` in each column of a smooth map (no binning)."""
    from scipy.optimize import curve_fit

    qc = 2 * np.pi * order / period
    win = np.pi / period
    mz = (qz > qc - win) & (qz < qc + win)
    q = qz[mz]

    def lor(x, B, A, x0, g):
        return B + A / (1 + ((x - x0) / g) ** 2)

    fw = []
    for j in range(len(qx)):
        y = S[mz, j]
        y = y / y.max()
        try:
            par, _ = curve_fit(lor, q, y, p0=(min(y[0], y[-1]), 1.0, qc, win / 8),
                               bounds=([0, 0, qc - win / 2, 1e-5], [np.inf, np.inf, qc + win / 2, 4 * win]),
                               maxfev=4000)
            ok = par[1] > 0.5 * max(par[0], 1e-3) and 2 * par[3] < 1.5 * win
            fw.append(2 * par[3] if ok else np.nan)
        except Exception:
            fw.append(np.nan)
    return np.array(fw)


def sheet_exponent(q, fw, period: float | None = None):
    """Fit FWHM(q) = w0 + a q^z to the contiguous run of good widths from low q.

    w0 is the q-independent minimum width (finite stack, absorption, resolution);
    Salditt fits a model the same way (Sec. IV, Fig. 6). Widths above half the
    zone are dropped: there the sheets overlap and stop broadening.
    Returns z, mask of points used, and the fitted curve parameters (w0, a, z).
    """
    from scipy.optimize import curve_fit

    q = np.asarray(q, dtype=float)
    fw = np.asarray(fw, dtype=float)
    used = np.zeros(fw.shape, bool)
    fin = np.nonzero(np.isfinite(fw))[0]
    if fin.size < 4:
        return float("nan"), used, None
    start = fin[0]
    bad = np.nonzero(~np.isfinite(fw))[0]
    stop = next((b for b in bad if b > start), len(fw))
    used[start:stop] = True
    if period is not None:
        used &= fw < 0.5 * np.pi / period
    if used.sum() < 4:
        return float("nan"), used, None

    def model(x, lw0, la, z):
        return np.log(np.exp(lw0) + np.exp(la) * x**z)

    w0 = float(np.min(fw[used]))
    try:
        par, _ = curve_fit(model, q[used], np.log(fw[used]),
                           p0=(np.log(w0), np.log(10.0), 2.0),
                           bounds=([-15, -10, 0.5], [0, 15, 5]), maxfev=5000)
    except Exception:
        return float("nan"), used, None
    return float(par[2]), used, (float(np.exp(par[0])), float(np.exp(par[1])), float(par[2]))


def zone_integral(qx, qz, I_diff, period: float, order: int = 2):
    """Integrate the diffuse intensity over one Brillouin zone 2 pi / d around a sheet.

    Cross terms (i != j) oscillate and cancel; the result follows the average
    self-correlation spectrum (Salditt Sec. V, the "integration method").
    """
    lo, hi = (2 * order - 1) * np.pi / period, (2 * order + 1) * np.pi / period
    m = (qz >= lo) & (qz <= hi)
    pos = qx > 0
    return qx[pos], np.trapezoid(I_diff[m][:, pos], qz[m], axis=0)


def self_psd(z_list, drho, dx, absorb: float = 0.0):
    """Contrast- and depth-weighted mean |h_k(q)|^2 of the interfaces (what the zone
    integral should follow). Returns q > 0, P(q)."""
    z = np.asarray(z_list, dtype=float)
    K, R, N = z.shape
    zm = z.mean(axis=(1, 2))
    w = (np.asarray(drho) * np.exp(-absorb * (zm.max() - zm))) ** 2
    H = np.fft.fft(z - z.mean(axis=-1, keepdims=True), axis=-1)
    P = (np.abs(H) ** 2).mean(axis=1) * dx / N  # [K, N]
    P = (w[:, None] * P).sum(axis=0) / w.sum()
    q = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    return q[q > 0], P[q > 0]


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
