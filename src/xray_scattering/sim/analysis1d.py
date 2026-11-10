from __future__ import annotations

import numpy as np

from xray_scattering.sim.hankel import cosine_taper


def empirical_correlation_1d(h: np.ndarray, dx: float, nlag: int | None = None):
    """C(x) from a profile via FFT autocorrelation, non-negative lags only."""
    h0 = np.asarray(h, dtype=float)
    h0 = h0 - h0.mean()
    N = h0.size
    ac = np.fft.ifft(np.abs(np.fft.fft(h0)) ** 2).real / N
    nlag = N // 2 if nlag is None else int(nlag)
    lag = np.arange(nlag) * dx
    return lag, ac[:nlag]


def invert_C_1d(qx, S, qz: float, sigma: float, x, Xmax: float):
    """Recover C(x) from Born S_diff(q_x) by inverting the cosine transform.

    With H(q) = S / (2 e^{-q_z² σ²}/q_z²) = ∫_0^X cos(q x) K(x) dx and K = e^{q_z² C} - 1,
    the half-line inverse is K(x) = (2/π) ∫_0^∞ cos(q x) H(q) dq.
    The q-window is finite, so this is truncated.
    """
    qx = np.asarray(qx, dtype=float)
    S = np.asarray(S, dtype=float)
    x = np.asarray(x, dtype=float)
    order = np.argsort(qx)
    q = qx[order]
    s = np.maximum(S[order], 0.0)
    pref = np.exp(-(qz**2) * sigma**2) / (qz**2 + 1e-30)
    H = s / (2.0 * pref + 1e-30)
    integrand = H[None, :] * np.cos(x[:, None] * q[None, :])
    K = (2.0 / np.pi) * np.trapezoid(integrand, q, axis=1)
    C = np.log(np.clip(1.0 + K, 1e-8, None)) / (qz**2 + 1e-30)
    C = C * cosine_taper(x, Xmax)
    return np.clip(C, -5.0 * sigma**2, 5.0 * sigma**2)
