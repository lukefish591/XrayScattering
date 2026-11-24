"""Kinetic roughening of a growing film: the governing equations behind Salditt (1996).

A film grows at a mean velocity v. Write the height as vt + h(x, t), with h the
fluctuation. The linear growth equations are

    dh/dt = -nu |q|^p h_q - kappa q^4 h_q + eta_q          (Fourier space)

with p = 2 for Edwards-Wilkinson (EW), kappa > 0 for Mullins surface diffusion
and nu = kappa = 0 for random deposition (RD). eta is white noise,
<eta(x,t) eta(x',t')> = D delta(x - x') delta(t - t'). KPZ adds
(lambda/2)(dh/dx)^2 in real space.

Each linear mode relaxes independently at rate omega(q) = nu |q|^p + kappa q^4,
so it can be integrated exactly over any step:

    h_q(t + dt) = h_q(t) e^{-omega dt} + noise,  var = D (1 - e^{-2 omega dt}) / (2 omega)

and the spectrum is P(q, t) = D (1 - e^{-2 omega t}) / (2 omega) when h(x, 0) = 0.
This holds in any dimension; in 1D the stationary q^-2 means Hurst H = 1/2,
on a 2D surface it is the borderline H = 0 (logarithmic correlations).

Units: x and h in Å, "time" in Å of deposited film (v = 1), nu in Å^(p-1).
PSD normalisation: sigma^2 = int P(q) dq / 2 pi (1D), int P d^2q / (2 pi)^2 (2D).
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

MODELS = ("random deposition", "Edwards-Wilkinson", "Mullins", "KPZ")

# KPZ on a grid needs some surface tension: with nu -> 0 the (dh/dx)^2 term
# steepens grid-scale slopes without bound and the explicit step shrinks to
# nothing. Layers grown with lambda != 0 use nu >= kpz_nu_min(lambda). The
# 0.6 Å floor was found by trial: stable in < 2 s for lambda 0.5-4 at D = 4,
# dx = 4 Å, while 0.4-0.5 Å still diverged at lambda = 4. A step cap turns
# any remaining blow-up into an error instead of a hang.
KPZ_MAX_STEPS = 60_000


def kpz_nu_min(lam: float) -> float:
    return 0.6 if lam else 0.0


@dataclass(frozen=True)
class GrowthParams:
    """1+1D growth. Defaults are EW with nu from Salditt sample A (Sec. IV)."""

    model: str = "Edwards-Wilkinson"
    nu: float = 8.4  # Å, EW relaxation coefficient
    kappa: float = 0.0  # Å^3, Mullins (surface diffusion)
    lam: float = 0.0  # KPZ nonlinearity (dimensionless with v = 1)
    p: float = 2.0  # relaxation power: omega = nu |q|^p
    D: float = 4.0  # noise strength, Å^2 (per Å of growth, per Å of x)
    N: int = 512
    dx: float = 4.0  # Å
    seed: int = 1
    n_real: int = 4  # independent realisations, averaged in statistics

    def omega(self, q):
        q = np.abs(np.asarray(q, dtype=float))
        m = self.model
        if m == "random deposition":
            return np.zeros_like(q)
        if m == "Mullins":
            return self.kappa * q**4
        return self.nu * q**self.p + self.kappa * q**4


def qgrid(N: int, dx: float):
    return 2 * np.pi * np.fft.fftfreq(N, d=dx)


def _noise_amp(omega, dt, D, dx, ndim=1):
    """Std of the exact noise increment per Fourier coefficient of unit white noise."""
    with np.errstate(divide="ignore", invalid="ignore"):
        var = np.where(omega > 0, (1 - np.exp(-2 * omega * dt)) / (2 * omega), dt)
    return np.sqrt(D * var / dx**ndim)


def ew_spectrum(q, t, omega_fn, D: float):
    """Analytic P(q, t) = D (1 - e^{-2 omega t}) / (2 omega)."""
    w = omega_fn(q)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(w > 0, D * (1 - np.exp(-2 * w * t)) / (2 * w), D * t)


@dataclass
class GrowthRun:
    """Snapshots h[k, r, x] at times t[k]; x in Å."""

    p: GrowthParams
    t: np.ndarray
    h: np.ndarray
    x: np.ndarray = field(init=False)

    def __post_init__(self):
        self.x = np.arange(self.p.N) * self.p.dx

    def width(self):
        """Interface width w(t): rms of h about its mean, averaged over realisations."""
        hc = self.h - self.h.mean(axis=-1, keepdims=True)
        return np.sqrt((hc**2).mean(axis=(-1, -2)))

    def psd(self, k: int = -1):
        """(q > 0, P(q)) of snapshot k averaged over realisations."""
        H = np.fft.fft(self.h[k], axis=-1)
        P = (np.abs(H) ** 2).mean(axis=0) * self.p.dx / self.p.N
        q = qgrid(self.p.N, self.p.dx)
        m = q > 0
        return q[m], P[m]


def correlation_length(h: np.ndarray, dx: float, frac: float = 0.5) -> float:
    """Lateral xi: the lag where the autocorrelation C(r)/C(0) first drops below `frac`.

    h is [realisation, x]; C is averaged over realisations.
    """
    hc = h - h.mean(axis=-1, keepdims=True)
    H = np.fft.fft(hc, axis=-1)
    C = np.fft.ifft(np.abs(H) ** 2, axis=-1).real.mean(axis=0)
    c = C[: h.shape[-1] // 2] / C[0]
    i = np.nonzero(c < frac)[0]
    if not i.size or i[0] == 0:
        return float("nan")
    i = i[0]
    return float(dx * (i - 1 + (c[i - 1] - frac) / (c[i - 1] - c[i])))


def log_bin(q, P, n: int = 40):
    """Average P in n log-spaced q bins (for plotting noisy spectra)."""
    edges = np.geomspace(q.min(), q.max() * 1.0001, n + 1)
    qc, Pc = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (q >= a) & (q < b)
        if m.any():
            qc.append(np.sqrt(a * b))
            Pc.append(P[m].mean())
    return np.array(qc), np.array(Pc)


def grow(p: GrowthParams, times) -> GrowthRun:
    """Grow from a flat start and record h at each of `times` (Å of film, increasing)."""
    times = np.asarray(times, dtype=float)
    rng = np.random.default_rng(p.seed)
    q = qgrid(p.N, p.dx)
    w = p.omega(q)
    H = np.zeros((p.n_real, p.N), dtype=complex)
    out = np.empty((len(times), p.n_real, p.N))
    t_now = 0.0
    kpz = p.model == "KPZ" and p.lam != 0.0
    if kpz and p.nu < kpz_nu_min(p.lam):
        p = replace(p, nu=kpz_nu_min(p.lam))
        w = p.omega(q)
    for k, t_next in enumerate(times):
        if kpz:
            H = _kpz_advance(H, t_next - t_now, p, q, w, rng)
        else:
            H = _linear_step(H, t_next - t_now, p, w, rng)
        t_now = t_next
        out[k] = np.fft.ifft(H, axis=-1).real
    return GrowthRun(p, times, out)


def _linear_step(H, dt, p, w, rng):
    if dt <= 0:
        return H
    W = np.fft.fft(rng.standard_normal(H.shape), axis=-1)
    return H * np.exp(-w * dt) + W * _noise_amp(w, dt, p.D, p.dx)


def kpz_dt(p: GrowthParams) -> float:
    """Stable step for the explicit KPZ nonlinearity (linear part is exact)."""
    return 0.1 * p.dx**2 / max(p.nu, 1.0)


def _kpz_advance(H, dt_total, p, q, w, rng):
    """Exponential-Euler pseudo-spectral KPZ with 2/3 dealiasing.

    The step adapts so the nonlinear term moves a slope by at most ~10 % of a
    grid cell per step: dt <= 0.1 dx / (|lambda| max|dh/dx|).
    """
    keep = np.abs(q) < (2 / 3) * np.abs(q).max()
    t, dt_max, steps = 0.0, kpz_dt(p), 0
    while t < dt_total - 1e-12:
        steps += 1
        if steps > KPZ_MAX_STEPS:
            raise RuntimeError("KPZ growth became unstable (slopes diverged); increase nu or lower lambda")
        dh = np.fft.ifft(1j * q * H * keep, axis=-1).real
        smax = float(np.abs(dh).max()) + 1e-12
        dt = min(dt_max, 0.1 * p.dx / (abs(p.lam) * smax), dt_total - t)
        decay = np.exp(-w * dt)
        with np.errstate(divide="ignore", invalid="ignore"):
            phi = np.where(w > 0, (1 - decay) / w, dt)
        Nl = np.fft.fft(0.5 * p.lam * dh**2, axis=-1)
        Nl[..., 0] = 0.0  # mean velocity: drop, h is the fluctuation
        W = np.fft.fft(rng.standard_normal(H.shape), axis=-1)
        H = H * decay + Nl * phi + W * _noise_amp(w, dt, p.D, p.dx)
        t += dt
    return H


def log_times(t_max: float, n: int = 40, t_min: float = 1.0):
    return np.geomspace(t_min, t_max, n)


# --- multilayers -------------------------------------------------------------


@dataclass(frozen=True)
class StackParams:
    """Alternating Si / W growth. Each sublayer relaxes with its own nu.

    Defaults: Salditt sample A geometry [Si 68.5 / W 28.5] with nu_Si 8.4,
    nu_W 0 (Sec. IV). Bilayers are counted from the substrate.
    """

    d_si: float = 68.5
    d_w: float = 28.5
    nu_si: float = 8.4
    nu_w: float = 0.0
    n_bilayers: int = 20
    p: float = 2.0
    lam: float = 0.0
    D: float = 4.0
    N: int = 512
    dx: float = 4.0
    seed: int = 1
    n_real: int = 4

    @property
    def period(self) -> float:
        return self.d_si + self.d_w

    @property
    def nu_mean(self) -> float:
        return (self.d_si * self.nu_si + self.d_w * self.nu_w) / self.period


@dataclass
class Stack:
    """Interfaces from the substrate up: z0[k] mean height, h[k, r, x] fluctuation,
    top[k] the material above interface k ("Si" or "W")."""

    sp: StackParams
    z0: np.ndarray
    h: np.ndarray
    top: list

    @property
    def x(self):
        return np.arange(self.sp.N) * self.sp.dx


def grow_stack(sp: StackParams) -> Stack:
    """Grow Si then W, n_bilayers times, on a flat substrate; record every interface."""
    rng = np.random.default_rng(sp.seed)
    q = qgrid(sp.N, sp.dx)
    H = np.zeros((sp.n_real, sp.N), dtype=complex)
    z, z0, hs, top = 0.0, [0.0], [np.zeros((sp.n_real, sp.N))], []
    for _ in range(sp.n_bilayers):
        for mat, d, nu in (("Si", sp.d_si, sp.nu_si), ("W", sp.d_w, sp.nu_w)):
            gp = GrowthParams(
                model="KPZ" if sp.lam else "Edwards-Wilkinson",
                nu=max(nu, kpz_nu_min(sp.lam)) if sp.lam else nu, lam=sp.lam, p=sp.p, D=sp.D, N=sp.N, dx=sp.dx, n_real=sp.n_real,
            )
            w = gp.omega(q)
            H = _kpz_advance(H, d, gp, q, w, rng) if sp.lam else _linear_step(H, d, gp, w, rng)
            z += d
            top.append(mat)
            z0.append(z)
            hs.append(np.fft.ifft(H, axis=-1).real)
    top.append("vacuum")
    return Stack(sp, np.array(z0), np.array(hs), top)


def cross_correlation(stack: Stack, lag: int, start: int | None = None):
    """Normalised replication c(q) = Re<H_i H_j*> / sqrt(<|H_i|^2><|H_j|^2>), j = i + lag.

    Averaged over realisations and over pairs from `start` (default: top half).
    Returns q > 0, c(q), and the mean vertical separation of the pairs (Å).
    """
    sp = stack.sp
    K = len(stack.z0)
    start = K // 2 if start is None else start
    Hs = np.fft.fft(stack.h, axis=-1)
    num = den_i = den_j = 0.0
    sep = []
    for i in range(max(start, 1), K - lag):
        a, b = Hs[i], Hs[i + lag]
        num = num + (a * b.conj()).real.mean(axis=0)
        den_i = den_i + (np.abs(a) ** 2).mean(axis=0)
        den_j = den_j + (np.abs(b) ** 2).mean(axis=0)
        sep.append(stack.z0[i + lag] - stack.z0[i])
    q = qgrid(sp.N, sp.dx)
    m = q > 0
    c = num / np.sqrt(den_i * den_j)
    return q[m], c[m], float(np.mean(sep))


def xi_perp_measured(stack: Stack, lag: int | None = None):
    """Vertical correlation length from replication: xi_perp(q) = -dz / ln c(q)."""
    lag = 2 if lag is None else lag  # one bilayer
    q, c, dz = cross_correlation(stack, lag)
    # Keep q below the first point where replication is lost; beyond it c is noise.
    lost = np.nonzero(c < 0.1)[0]
    qmax = q[lost[0]] if lost.size else np.inf
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = np.where((c > 0.1) & (c < 0.95) & (q < qmax), -dz / np.log(c), np.nan)
    return q, xi, dz


# --- 2+1D surfaces -------------------------------------------------------------


def ew_surface_2d(N: int, dx: float, t: float, nu: float, D: float, seed: int = 1, p: float = 2.0):
    """One 2D EW interface after growing a film of thickness t, drawn spectrally."""
    rng = np.random.default_rng(seed)
    q1 = qgrid(N, dx)
    qq = np.sqrt(q1[:, None] ** 2 + q1[None, :] ** 2)
    P = ew_spectrum(qq, t, lambda q: nu * q**p, D)
    W = np.fft.fft2(rng.standard_normal((N, N)))
    return np.fft.ifft2(W * np.sqrt(P) / dx).real


def self_affine_surface_2d(N: int, dx: float, sigma: float, xi: float, H: float, seed: int = 1):
    """Self-affine 2D surface, P(q) ~ (1 + (q xi)^2)^-(1+H), scaled to rms sigma."""
    rng = np.random.default_rng(seed)
    q1 = qgrid(N, dx)
    qq = np.sqrt(q1[:, None] ** 2 + q1[None, :] ** 2)
    P = (1 + (qq * xi) ** 2) ** (-(1 + H))
    W = np.fft.fft2(rng.standard_normal((N, N)))
    h = np.fft.ifft2(W * np.sqrt(P)).real
    return h * sigma / h.std()


def phase_screen_S(hs, qz: float):
    """Diffuse part of |FFT e^{i q_z h}|^2 averaged over surfaces (per pixel); no 1/q_z^2."""
    F = np.array([np.fft.fft2(np.exp(1j * qz * h)) for h in hs])
    coh = np.abs(F.mean(axis=0)) ** 2
    inc = (np.abs(F) ** 2).mean(axis=0) - coh
    if len(hs) > 1:
        inc = inc * len(hs) / (len(hs) - 1)
    return np.maximum(inc, 0.0) / hs[0].size


def radial_average(I, dx: float, nbins: int = 40):
    """Log-binned radial average of a 2D FFT-ordered array; returns q, I(q)."""
    N = I.shape[0]
    q1 = qgrid(N, dx)
    qq = np.sqrt(q1[:, None] ** 2 + q1[None, :] ** 2)
    m = qq > 0
    return log_bin(qq[m], I[m], nbins)


def log_slope_B(r, g, rmin: float, rmax: float) -> float:
    """B in C(r) = A - B ln r, from g(r) = 2B ln r + c."""
    m = (r >= rmin) & (r <= rmax)
    if m.sum() < 3:
        return float("nan")
    return float(np.polyfit(np.log(r[m]), g[m], 1)[0] / 2)


def radial_g(h: np.ndarray, dx: float, nbins: int = 40):
    """Height-difference function g(r) = <(h(r') - h(r'+r))^2>, radially averaged."""
    N = h.shape[0]
    hc = h - h.mean()
    Hf = np.fft.fft2(hc)
    C = np.fft.ifft2(np.abs(Hf) ** 2).real / hc.size
    i = np.fft.fftfreq(N) * N
    r = np.sqrt(i[:, None] ** 2 + i[None, :] ** 2) * dx
    edges = np.geomspace(dx, N * dx / 4, nbins + 1)
    rc, g = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (r >= a) & (r < b)
        if m.any():
            rc.append(np.sqrt(a * b))
            g.append(2 * (C[0, 0] - C[m].mean()))
    return np.array(rc), np.array(g)
