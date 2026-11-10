from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from xray_scattering.sim.correlations import correlation_function
from xray_scattering.sim.params import SurfaceParams1D


def C_of_x(p: SurfaceParams1D):
    """Return C(x) for the 1D profile; x is signed, C depends on |x|."""

    def f(x):
        return correlation_function(
            p.family, np.abs(np.asarray(x, dtype=float)), p.sigma, p.xi, p.h, p.B, p.xi_ir, p.a_uv
        )

    return f


@dataclass
class Profile:
    z: np.ndarray
    x: np.ndarray
    dx: float
    params: SurfaceParams1D


def generate_profile(C_of_x_fn, N: int, dx: float, rng: np.random.Generator):
    """FFT-filtered Gaussian line with target C(|x|). Mirrors generate_field in 2D."""
    x = (np.arange(N) - N // 2) * dx
    C = np.asarray(C_of_x_fn(x), dtype=float)
    P = np.maximum(np.fft.fft(np.fft.ifftshift(C)).real, 0.0)
    noise = rng.normal(size=N)
    z = np.fft.ifft(np.fft.fft(np.fft.ifftshift(noise)) * np.sqrt(P)).real
    c0 = float(C[N // 2])
    z *= np.sqrt(max(c0, 1e-30)) / (z.std() + 1e-15)
    return z, x


def generate_profile_1d(p: SurfaceParams1D) -> Profile:
    N = int(p.N)
    if N < 16 or N > 1_000_000:
        raise ValueError("N must be between 16 and 1,000,000")
    dx = float(p.L) / N
    rng = np.random.default_rng(int(p.seed))
    z, x = generate_profile(C_of_x(p), N, dx, rng)
    return Profile(z=z, x=x, dx=dx, params=p)
