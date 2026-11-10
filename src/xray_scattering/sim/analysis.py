from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import curve_fit, least_squares

from xray_scattering.sim.correlations import correlation_function
from xray_scattering.sim.gisaxs import (
    DiffuseEngine,
    born_S_analytic,
    footprint_specular,
    line_geometry,
    qpar_grid,
    reflection,
    wavenumber,
)
from xray_scattering.sim.hankel import cosine_taper, hankel0, inverse_hankel0
from xray_scattering.sim.params import MeasureParams, SurfaceParams
from xray_scattering.sim.surface import Surface, generate_field


def empirical_correlation(z: np.ndarray, dx: float, nbins: int = 36, rmax: float | None = None):
    """Isotropic C(R) from a map via FFT autocorrelation."""
    z0 = z - z.mean()
    ac = np.fft.ifft2(np.abs(np.fft.fft2(z0)) ** 2).real / z.size
    ac = np.fft.fftshift(ac)
    N = z.shape[0]
    if rmax is None:
        rmax = 0.35 * N * dx
    bins = np.linspace(0.0, rmax, nbins + 1)
    rs = 0.5 * (bins[1:] + bins[:-1])
    x = (np.arange(N) - N // 2) * dx
    rij = np.hypot(x[:, None], x[None, :])
    b = np.digitize(rij.ravel(), bins) - 1
    a = ac.ravel()
    keep = (b >= 0) & (b < nbins)  # single pass; a per-bin mask loop is too slow at N=5000
    counts = np.bincount(b[keep], minlength=nbins)
    sums = np.bincount(b[keep], weights=a[keep], minlength=nbins)
    vals = np.divide(sums, counts, out=np.zeros(nbins), where=counts > 0)
    return rs, vals


def radial_psd_from_C(q, C_of_R, Rmax: float, nR: int = 800):
    R = np.linspace(0.0, Rmax, nR)
    C = np.asarray(C_of_R(R), dtype=float) * cosine_taper(R, Rmax)
    return np.maximum(2.0 * np.pi * hankel0(q, R, C), 1e-30)


def invert_C_from_sdiff(qpar, intensity, qz: float, sigma: float, R, Rmax: float):
    """Recover C(R) from noiseless-ish S_diff via inverse Hankel of PRB (2.28b)."""
    qpar = np.asarray(qpar, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    order = np.argsort(qpar)
    q = qpar[order]
    I = np.maximum(intensity[order], 0.0)
    pref = np.exp(-(qz**2) * sigma**2) / (qz**2 + 1e-30)
    H = I / (pref + 1e-30)
    f = inverse_hankel0(R, q, H)
    arg = np.clip(1.0 + f, 1e-8, None)
    C = np.log(arg) / (qz**2 + 1e-30)
    C = C * cosine_taper(R, Rmax)
    # C(0) should be ~ sigma^2; clip wild inversion
    return np.clip(C, -5.0 * sigma**2, 5.0 * sigma**2)


def _model_sdiff(qpar, sigma, xi, h, qz, Rmax, family="self-affine"):
    R = np.linspace(0.0, Rmax, 560)

    def C_of_R(r):
        return correlation_function(family, r, sigma, xi, h)

    C = C_of_R(R) * cosine_taper(R, Rmax)
    kernel = np.exp(qz**2 * C) - 1.0
    s = hankel0(qpar, R, kernel)
    pref = np.exp(-(qz**2) * sigma**2) / (qz**2 + 1e-30)
    return pref * s


def fit_self_affine(qpar, intensity, qz: float, Rmax: float, p0: SurfaceParams):
    """Least-squares σ, ξ, h against Born S_diff. Uncertainties from pcov."""
    qpar = np.asarray(qpar, dtype=float).ravel()
    y = np.asarray(intensity, dtype=float).ravel()
    y = np.maximum(y, 0.0)
    scale = float(np.max(y) + 1e-30)
    yn = y / scale
    family = p0.family if p0.family in ("self-affine", "gaussian") else "self-affine"

    def f(q, sigma, xi, h):
        hh = 1.0 if family == "gaussian" else h
        s = _model_sdiff(q, sigma, xi, hh, qz, Rmax, family=family)
        return s / (np.max(s) + 1e-30)

    bounds = ([0.3, 5.0, 0.15], [25.0, min(Rmax, 250.0), 0.95])
    p_init = (
        float(np.clip(p0.sigma, 0.4, 24.0)),
        float(np.clip(p0.xi, 6.0, bounds[1][1] - 1)),
        float(np.clip(p0.h, 0.16, 0.94)),
    )
    try:
        popt, pcov = curve_fit(
            f,
            qpar,
            yn,
            p0=p_init,
            bounds=bounds,
            maxfev=1200,
        )
        perr = np.sqrt(np.clip(np.diag(pcov), 0.0, None))
    except Exception:
        popt = np.array(p_init)
        perr = np.array([np.nan, np.nan, np.nan])
    names = ("sigma", "xi", "h")
    return {n: (float(v), float(e)) for n, v, e in zip(names, popt, perr)}


@dataclass
class FitLine:
    """q∥ line the live app feeds to the self-affine fitter.

    Specular has no q∥: unidentified_xi_h is True and used_aux_rocking
    means the intensities came from a noiseless rocking kernel (a cheat,
    not a recovery from the specular scan).
    """

    qpar: np.ndarray
    intensity: np.ndarray
    qz_ref: float
    scan: str
    used_aux_rocking: bool
    unidentified_xi_h: bool


def fit_line_from_measurement(surface: Surface, m: MeasureParams) -> FitLine:
    """Same forward+line selection as the live two-column view."""
    from xray_scattering.sim.forward import simulate_measurement

    det = simulate_measurement(surface, m)
    if det.scan == "qmap":
        mid = det.intensity.shape[0] // 2
        return FitLine(
            qpar=np.asarray(det.x, dtype=float),
            intensity=np.asarray(det.intensity[mid], dtype=float),
            qz_ref=float(det.y[mid]),
            scan="qmap",
            used_aux_rocking=False,
            unidentified_xi_h=False,
        )
    if det.scan == "specular":
        aux = simulate_measurement(
            surface,
            MeasureParams(**{**m.__dict__, "scan": "rocking", "n_pts": 61, "noise": 0.0}),
        )
        return FitLine(
            qpar=np.abs(aux.qpar),
            intensity=np.asarray(aux.intensity, dtype=float),
            qz_ref=aux.qz_ref,
            scan="specular",
            used_aux_rocking=True,
            unidentified_xi_h=True,
        )
    return FitLine(
        qpar=np.abs(det.qpar),
        intensity=np.asarray(det.intensity, dtype=float),
        qz_ref=det.qz_ref,
        scan=det.scan,
        used_aux_rocking=False,
        unidentified_xi_h=False,
    )


def rebuild_from_C(C_of_R, N: int, dx: float, seed: int):
    """Random-phase surface with the same C(R). Not the original map."""
    rng = np.random.default_rng(int(seed) + 991)
    z, x = generate_field(C_of_R, N, dx, rng)
    return z, x


@dataclass
class AnalysisResult:
    R: np.ndarray
    C_true: np.ndarray
    C_emp: np.ndarray
    C_fit: np.ndarray
    C_inv: np.ndarray
    q: np.ndarray
    P_true: np.ndarray
    P_fit: np.ndarray
    fit: dict
    z_rebuild: np.ndarray
    note: str


def analyse(surface: Surface, qpar, intensity, qz: float, fit: dict | None = None) -> AnalysisResult:
    """Curves for the live view. Pass ``fit`` (name -> (value, error)) to reuse a
    joint fit; otherwise the legacy single-line normalised fit runs."""
    p = surface.params
    Rmax = max(6.0 * p.xi, 0.4 * p.L)
    R = np.linspace(0.0, min(Rmax, 0.45 * p.L), 180)
    C_true = surface.C_of_R(R)
    rs, C_emp_raw = empirical_correlation(surface.z, surface.dx, nbins=32, rmax=R[-1])
    C_emp = np.interp(R, rs, C_emp_raw, left=C_emp_raw[0], right=C_emp_raw[-1])
    legacy = fit is None
    if legacy:
        fit = fit_self_affine(qpar, intensity, qz, Rmax, p)

    def C_fit_of(r):
        return correlation_function(
            "gaussian" if p.family == "gaussian" else "self-affine",
            r,
            fit["sigma"][0],
            fit["xi"][0],
            fit["h"][0],
        )

    identified = all(np.isfinite(fit[k][0]) for k in ("sigma", "xi", "h"))
    C_fit = C_fit_of(R) if identified else np.full_like(R, np.nan)
    C_inv = np.full_like(R, np.nan)
    if legacy:
        try:
            C_inv = invert_C_from_sdiff(qpar, intensity, qz, fit["sigma"][0], R, Rmax)
        except Exception:
            pass
    q = np.linspace(1e-3, 0.25, 80)
    P_true = radial_psd_from_C(q, surface.C_of_R, Rmax)
    if identified:
        P_fit = radial_psd_from_C(q, C_fit_of, Rmax)
        z_reb, _ = rebuild_from_C(C_fit_of, surface.N, surface.dx, seed=p.seed + 3)
    else:
        P_fit = np.full_like(q, np.nan)
        z_reb = np.full_like(surface.z, np.nan)
    note = (
        "Rebuilt map is a random-phase draw from the fitted C(R). "
        "It is NOT the original surface — scattering measures intensity, not phase."
    )
    return AnalysisResult(
        R=R,
        C_true=C_true,
        C_emp=C_emp,
        C_fit=C_fit,
        C_inv=C_inv,
        q=q,
        P_true=P_true,
        P_fit=P_fit,
        fit=fit,
        z_rebuild=z_reb,
        note=note,
    )


# --------------------------------------------------------------------------
# Joint multi-angle fit with a free scale and honest, assumption-stated errors
# --------------------------------------------------------------------------
REL_FLOOR = 0.03  # assumed per-point relative error floor (systematics)


@dataclass
class DiffuseLine:
    """One in-plane scan: absolute intensities plus the known optics."""

    alpha_deg: float
    qpar: np.ndarray
    intensity: np.ndarray
    rel_err: np.ndarray
    qz1: complex
    prefactor: float  # |t_i t_f|² × footprint, divided out of the model, not the data


@dataclass
class SurfaceFit:
    params: dict  # name -> (value, 1σ error); errors are NaN when not estimable
    chi2_red: float
    dof: int
    at_bound: tuple
    degenerate: bool
    unidentified_xi_h: bool
    scan: str
    n_lines: int
    alphas_deg: tuple
    note: str = ""


def collect_lines(surface: Surface, m: MeasureParams) -> list[DiffuseLine]:
    """Three in-plane scans at α, 1.5α, 2.25α (a joint fit needs q_z spread).

    Noise and resolution are applied exactly as for the displayed scan, with
    one shared normalisation so the q_z dependence of the scale survives.
    """
    from xray_scattering.sim.forward import _add_noise, _convolve_resolution

    eng = DiffuseEngine(surface, m)
    q = qpar_grid(surface, m, int(m.n_pts))
    a0 = float(m.alpha_deg)
    alphas = sorted({round(a0, 4), round(min(1.5 * a0, 2.5), 4), round(min(2.25 * a0, 3.5), 4)})
    res = eng.resolved(q)
    raw = []
    for a in alphas:
        g = line_geometry(m, a)
        I = g["tfac"] * g["foot"] * eng.S(q, g["qz1"])
        raw.append((a, g, _convolve_resolution(q, I, m.dq)))
    ref = max(float(np.max(I[res])) for _, _, I in raw) + 1e-30
    rng = np.random.default_rng(int(m.seed) + 31)
    lines = []
    scale = max(m.counts_scale, 1.0)
    for a, g, I in raw:
        In = _add_noise(I / ref, m, rng)
        rel = np.sqrt(REL_FLOOR**2 + (m.noise**2) / np.maximum(In * scale, 1.0))
        ok = res & np.isfinite(In) & (In > 1e-9)
        lines.append(
            DiffuseLine(
                alpha_deg=a,
                qpar=q[ok],
                intensity=In[ok] * ref,
                rel_err=rel[ok],
                qz1=g["qz1"],
                prefactor=g["tfac"] * g["foot"],
            )
        )
    return lines


def _unpack(theta, fixed_h):
    lnA, sigma, xi = theta[0], theta[1], theta[2]
    h = 1.0 if fixed_h else theta[3]
    return lnA, sigma, xi, h


def fit_joint(lines: list[DiffuseLine], family: str, L: float) -> SurfaceFit:
    """Least squares in log-intensity: free scale A, σ, ξ, h shared by all lines.

    Errors come from the Jacobian with the stated relative errors
    (``REL_FLOOR`` plus shot noise). Nothing is normalised away, so σ is
    constrained by the absolute scale and its q_z dependence across lines.
    """
    fam = "gaussian" if family == "gaussian" else "self-affine"
    fixed_h = fam == "gaussian"
    Rmax = 0.5 * L
    names = ("lnA", "sigma", "xi", "h")
    lo = np.array([-60.0, 0.3, 5.0, 0.15])
    hi = np.array([60.0, 30.0, 0.4 * L, 0.95])
    nfree = 3 if fixed_h else 4

    data = np.concatenate([np.log(l.intensity) for l in lines])
    wgt = np.concatenate([1.0 / l.rel_err for l in lines])

    def model_ln(sigma, xi, h):
        out = []
        for l in lines:
            def C_of_R(r, _s=sigma, _x=xi, _h=h):
                return correlation_function(fam, r, _s, _x, _h)

            S = born_S_analytic(l.qpar, l.qz1, C_of_R, Rmax)
            out.append(np.log(np.maximum(l.prefactor * S, 1e-300)))
        return np.concatenate(out)

    def resid(theta):
        lnA, sigma, xi, h = _unpack(theta, fixed_h)
        return (data - (lnA + model_ln(sigma, xi, h))) * wgt

    # coarse grid with the scale solved in closed form, then polish the best few
    starts = []
    for s0 in (2.5, 5.0, 10.0):
        for x0 in (15.0, 40.0, 100.0):
            for h0 in ((1.0,) if fixed_h else (0.3, 0.6, 0.9)):
                if x0 > hi[2]:
                    continue
                ml = model_ln(s0, x0, h0)
                lnA = float(np.sum(wgt**2 * (data - ml)) / np.sum(wgt**2))
                chi2 = float(np.sum(((data - lnA - ml) * wgt) ** 2))
                starts.append((chi2, [lnA, s0, x0] + ([] if fixed_h else [h0])))
    starts.sort(key=lambda t: t[0])
    best = None
    for _, x0 in starts[:3]:
        try:
            r = least_squares(
                resid,
                np.array(x0, dtype=float),
                bounds=(lo[:nfree], hi[:nfree]),
                x_scale=np.array([1.0, 2.0, 20.0, 0.2][:nfree]),
                max_nfev=80,
            )
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    n = int(data.size)
    dof = max(n - nfree, 1)
    if best is None:
        nan = (float("nan"), float("nan"))
        return SurfaceFit({"sigma": nan, "xi": nan, "h": nan}, float("nan"), dof, (), True, False,
                          "inplane", len(lines), tuple(l.alpha_deg for l in lines), "fit failed")
    theta = best.x
    chi2 = float(2.0 * best.cost)
    J = best.jac
    JTJ = J.T @ J
    try:
        cond = float(np.linalg.cond(JTJ))
        cov = np.linalg.inv(JTJ)
        err = np.sqrt(np.clip(np.diag(cov), 0.0, None))
    except np.linalg.LinAlgError:
        cond, err = float("inf"), np.full(nfree, np.nan)
    degenerate = (not np.isfinite(cond)) or cond > 1e9
    err = err * np.sqrt(max(chi2 / dof, 1.0))  # inflate when the model misfits
    at_bound = tuple(
        names[i]
        for i in range(nfree)
        if i > 0 and (theta[i] - lo[i] < 0.01 * (hi[i] - lo[i]) or hi[i] - theta[i] < 0.01 * (hi[i] - lo[i]))
    )
    lnA, sigma, xi, h = _unpack(theta, fixed_h)
    e_h = 0.0 if fixed_h else float(err[3])
    params = {
        "sigma": (float(sigma), float(err[1])),
        "xi": (float(xi), float(err[2])),
        "h": (float(h), e_h),
    }
    red = chi2 / dof
    notes = [f"{len(lines)} in-plane scans at α = " + ", ".join(f"{l.alpha_deg:g}°" for l in lines)]
    notes.append(f"errors assume {100 * REL_FLOOR:.0f}% relative noise per point")
    if red > 3.0:
        notes.append(f"χ²/dof = {red:.1f}: the model does not describe the data (resolution, islands, or DWBA beyond the fit)")
    if at_bound:
        notes.append("at a fit bound: " + ", ".join(at_bound))
    if degenerate:
        notes.append("parameters are degenerate; errors are not meaningful")
    return SurfaceFit(params, red, dof, at_bound, degenerate, False, "inplane", len(lines),
                      tuple(l.alpha_deg for l in lines), "; ".join(notes))


def fit_specular_sigma(surface: Surface, m: MeasureParams) -> SurfaceFit:
    """σ from the specular curve alone (Fresnel × Névot–Croce); ξ, h unidentified."""
    from xray_scattering.sim.forward import simulate_measurement

    det = simulate_measurement(surface, m)
    qz = np.asarray(det.x, dtype=float)
    y = np.maximum(np.asarray(det.intensity, dtype=float), 1e-12 * float(np.max(det.intensity) + 1e-30))
    k = wavenumber(m.wavelength)
    n = 1.0 - m.delta_n + 1j * m.beta_n
    alpha = np.arcsin(np.clip(qz / (2.0 * k), 1e-6, 0.999))
    r, kz1 = reflection(alpha, n, k)
    base = np.abs(r) ** 2 * footprint_specular(alpha, m)
    qzq1 = np.real(qz * 2.0 * kz1)

    def resid(t):
        return (np.log(y) - np.log(base * np.exp(-qzq1 * t[0] ** 2) + 1e-300)) / REL_FLOOR

    best = least_squares(resid, [max(surface.params.sigma, 1.0)], bounds=([0.0], [60.0]), max_nfev=80)
    J = best.jac
    try:
        err = float(np.sqrt(np.linalg.inv(J.T @ J)[0, 0]))
    except np.linalg.LinAlgError:
        err = float("nan")
    nan = (float("nan"), float("nan"))
    return SurfaceFit(
        {"sigma": (float(best.x[0]), err), "xi": nan, "h": nan},
        float(2.0 * best.cost / max(qz.size - 1, 1)),
        max(qz.size - 1, 1),
        (),
        False,
        True,
        "specular",
        1,
        (),
        "Specular has no q∥: ξ and h are unidentified. σ assumes Gaussian heights.",
    )


def fit_surface(surface: Surface, m: MeasureParams) -> SurfaceFit:
    """Fit the measurement the way a real analysis would, for every scan type."""
    if m.scan == "specular":
        return fit_specular_sigma(surface, m)
    if m.scan == "rocking":
        line = fit_line_from_measurement(surface, m)
        Rmax = max(6.0 * surface.params.xi, 0.4 * surface.params.L)
        f = fit_self_affine(line.qpar, line.intensity, line.qz_ref, Rmax, surface.params)
        return SurfaceFit(f, float("nan"), 0, (), False, False, "rocking", 1, (float(m.alpha_deg),),
                          "Legacy coplanar rocking: normalised single-line fit, errors are not meaningful.")
    return fit_joint(collect_lines(surface, m), surface.params.family, surface.params.L)
