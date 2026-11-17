"""BornAgain metal/Si multilayer: specular and off-specular (optional dependency).

BornAgain 25 is native code with no macOS wheels on PyPI, so it is imported
lazily and every public function raises BornAgainUnavailable if it is missing.
Call available() first. See explorations/README.md section 7 for the build.

The metal is Mo (default) or Fe. Mo/Si is the system the growth-method
presets were taken from (Jergel, Holy et al.: evaporated vs sputtered Mo/Si,
with Mo5Si3 interlayers). Fe/Si is the earlier placeholder stack.

Optical constants are for Cu K-alpha (8.05 keV): delta from f1 ~ Z + f' and
bulk density, beta from NIST XCOM mu/rho at 8 keV. The same recipe gives the
Fe and Si values to within 3% of the CXRO tables. Not a measured sample.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass

import numpy as np

WAVELENGTH = 1.54  # Å (Cu K-alpha); fixed so the delta/beta below stay valid
FE = {"delta": 2.2e-5, "beta": 3.0e-6, "color": (0.90, 0.10, 0.05)}
SI = {"delta": 7.6e-6, "beta": 1.8e-7, "color": (0.05, 0.30, 0.95)}
MO = {"delta": 2.85e-5, "beta": 1.92e-6, "color": (0.55, 0.55, 0.60)}  # 10.22 g/cm3
MO5SI3 = {"delta": 2.34e-5, "beta": 1.40e-6, "color": (0.85, 0.65, 0.15)}  # 8.19 g/cm3
MATERIALS = {"Fe": FE, "Si": SI, "Mo": MO, "Mo5Si3": MO5SI3}
INTERLAYER = {"Mo": "Mo5Si3"}  # silicide formed at the metal/Si interfaces; none modelled for Fe


class BornAgainUnavailable(RuntimeError):
    pass


def available() -> bool:
    if sys.platform == "emscripten" or "pyodide" in sys.modules:
        return False
    try:
        _ba()
    except BornAgainUnavailable:
        return False
    return True


def _ba():
    try:
        import bornagain as ba

        ba.require_versions("bornagain>=25,<26")
    except Exception as exc:  # ImportError or version mismatch
        raise BornAgainUnavailable(f"BornAgain 25 not available: {exc}") from exc
    return ba


T_REF = 100.0  # Å: thickness at which the growth term equals sigma_growth


@dataclass(frozen=True)
class FeSiParams:
    sigma: float = 5.0  # rms roughness of the substrate (and every interface if sigma_growth=0), Å
    hurst: float = 0.5
    eta_x: float = 1000.0  # in-plane correlation length, Å
    eta_z: float = 1e5  # out-of-plane cross-correlation length, Å (huge = conformal)
    n_bilayers: int = 10
    d_metal: float = 40.0  # Å
    d_si: float = 60.0  # Å
    beta: float = 0.25  # growth exponent: roughness grows as t**beta with deposited thickness t
    sigma_growth: float = 0.0  # Å of roughness added after T_REF of growth; 0 = uniform sigma
    metal: str = "Mo"  # "Mo" or "Fe"
    d_mix_m_on_si: float = 0.0  # Å of silicide where metal was deposited on Si (Mo only)
    d_mix_si_on_m: float = 0.0  # Å of silicide where Si was deposited on metal (Mo only)

    @property
    def period(self) -> float:
        return sum(d for _, d in period_layers(self))


def period_layers(p: FeSiParams) -> list[tuple[str, float]]:
    """One period, bottom-up in growth order: Si, [silicide], metal, [silicide].

    Interlayers are dropped when their thickness is 0 or the metal has no silicide.
    """
    mix = INTERLAYER.get(p.metal)
    out = [("Si", p.d_si)]
    if mix and p.d_mix_m_on_si > 0:
        out.append((mix, p.d_mix_m_on_si))
    out.append((p.metal, p.d_metal))
    if mix and p.d_mix_si_on_m > 0:
        out.append((mix, p.d_mix_si_on_m))
    return out


def layers_top_down(p: FeSiParams) -> list[tuple[str, float]]:
    """All finite layers from the top of the stack down to the substrate."""
    return list(reversed(period_layers(p))) * int(p.n_bilayers)


def sigma_at(p: FeSiParams, t: float) -> float:
    """rms roughness after depositing t Å on the substrate (dynamic scaling).

    sigma(t)^2 = sigma_substrate^2 + (sigma_growth * (t / T_REF)**beta)^2: the
    substrate roughness plus an independent kinetic term that grows as t**beta
    (Family-Vicsek growth regime, before saturation).
    """
    kinetic = p.sigma_growth * (t / T_REF) ** p.beta if t > 0 else 0.0
    return float(np.hypot(p.sigma, kinetic))


def interface_sigmas(p: FeSiParams) -> list[float]:
    """Roughness of each interface, top of stack first, substrate surface last.

    One entry per layer of layers_top_down (its top interface) plus the
    substrate, which sits at t=0.
    """
    ds = [d for _, d in layers_top_down(p)]
    tops = np.cumsum(ds[::-1])[::-1]  # thickness grown below each layer's top
    return [sigma_at(p, float(t)) for t in tops] + [sigma_at(p, 0.0)]


# Growth-method presets: the two Mo/Si samples of Jergel, Holy et al.
# ("Comparison of interface quality in evaporated and sputtered Mo/Si
# multilayers for X-UV optics", ECM-18 abstract). Thermal UHV e-beam
# evaporation stands in for MBE (both deliver low-energy thermal atoms).
#   Stack (measured): evaporated Mo 19.4 / Si 38.8 / Mo5Si3 19.4 (Mo on Si) and
#     9.7 (Si on Mo), period 87.3 Å; sputtered Mo 48.9 / Si 28.0 / Mo5Si3 18.0
#     and 7.0, period 101.9 Å; 50 periods each, Cu K-alpha.
#   eta_x (measured): lateral xi 80 nm evaporated, 98 nm sputtered.
#   sigma (measured): 4.5 Å evaporated, 5.0 Å sputtered, one value for the whole
#     stack. Here sigma_growth is fitted so the rms over all
#     201 interfaces matches it (substrate sigma 3 Å assumed).
#   eta_z: they report much poorer vertical replication for sputtering. Their
#     replication parameter does not map one-to-one onto BornAgain's eta_z, so
#     1e5 Å (conformal) vs 300 Å (partial) is a qualitative choice.
#   beta, hurst: not measured there. Continuum growth classes in 2+1 D,
#     Barabasi & Stanley, "Fractal Concepts in Surface Growth" (CUP 1995): MBE,
#     conserved surface diffusion, beta = 1/5, alpha = 2/3; sputtering, KPZ,
#     beta ~ 0.24, alpha ~ 0.39.
#   Not modelled: the sputtered sample's float-glass substrate (Si here).
GROWTH_METHODS: dict[str, dict[str, float]] = {
    "MBE": dict(
        metal="Mo", n_bilayers=50, d_metal=19.4, d_si=38.8, d_mix_m_on_si=19.4, d_mix_si_on_m=9.7,
        sigma=3.0, beta=0.20, sigma_growth=1.86, hurst=0.65, eta_x=800, eta_z=100000,
    ),
    "sputtering": dict(
        metal="Mo", n_bilayers=50, d_metal=48.9, d_si=28.0, d_mix_m_on_si=18.0, d_mix_si_on_m=7.0,
        sigma=3.0, beta=0.24, sigma_growth=1.89, hurst=0.40, eta_x=980, eta_z=300,
    ),
}


def angles_to_q(ai_deg, af_deg):
    """In-plane-of-incidence (q_x, q_z) in 1/Å on the (alpha_f, alpha_i) grid.

    ai_deg has shape (n_ai,), af_deg (n_af,); both outputs are (n_af, n_ai),
    matching offspec()'s intensity array. Vacuum values (no refraction):
    q_x = k (cos af - cos ai), q_z = k (sin ai + sin af), k = 2 pi / lambda.
    """
    k = 2 * np.pi / WAVELENGTH
    AI, AF = np.meshgrid(np.radians(ai_deg), np.radians(af_deg))
    return k * (np.cos(AF) - np.cos(AI)), k * (np.sin(AI) + np.sin(AF))


def bragg_alpha(p: FeSiParams, order: int = 1) -> float:
    """Grazing angle (deg) of the m-th Bragg sheet, ignoring refraction."""
    return float(np.degrees(np.arcsin(order * WAVELENGTH / (2 * p.period))))


def stack_label(p: FeSiParams) -> str:
    return " / ".join(f"{n} {d:g} Å" for n, d in reversed(period_layers(p)))


def _build_explicit(p):
    """Vacuum / explicit layer list / substrate (paper samples: cofe_pt, wsi_salditt).

    p provides layers() (top-down dicts with name, d, delta, beta, sigma, color),
    substrate_layer(), and crosscorr_nm(): None for a common depth eta_z, or
    (depth nm, f0 1/nm, power) for a frequency-dependent cross-correlation.
    """
    ba = _ba()
    A = ba.angstrom
    transient = ba.ErfTransient()
    spec = p.crosscorr_nm()
    if spec is None:
        cross = ba.CommonDepthCrosscorrelation(p.eta_z * A)
    else:
        cross = ba.SpatialFrequencyCrosscorrelation(*spec)

    def rough(sigma):
        return ba.Roughness(
            ba.SelfAffineFractalModel(sigma * A, p.hurst, p.eta_x * A, 0.5), transient, cross
        )

    mats = {}

    def mat(l):
        key = (l["name"], l["delta"], l["beta"])
        if key not in mats:
            mats[key] = ba.RefractiveMaterial(l["name"], l["color"], l["delta"], l["beta"])
        return mats[key]

    s = ba.Sample()
    s.addLayer(ba.Layer(ba.Vacuum()))
    for l in p.layers():
        s.addLayer(ba.Layer(mat(l), l["d"] * A, rough(l["sigma"])))
    sub = p.substrate_layer()
    s.addLayer(ba.Layer(mat(sub), rough(sub["sigma"])))
    return s


def build_sample(p):
    """Vacuum / [period] x n / Si substrate. A layer's roughness is its top interface.

    p may also be a cofe_pt.CoFePtParams, built from its explicit layer list.
    """
    if not isinstance(p, FeSiParams):
        return _build_explicit(p)
    ba = _ba()
    A = ba.angstrom
    transient = ba.ErfTransient()
    cross = ba.CommonDepthCrosscorrelation(p.eta_z * A)

    sig = iter(interface_sigmas(p))

    def rough():
        return ba.Roughness(
            ba.SelfAffineFractalModel(next(sig) * A, p.hurst, p.eta_x * A, 0.5), transient, cross
        )

    mats = {
        n: ba.RefractiveMaterial(n, d["color"], d["delta"], d["beta"]) for n, d in MATERIALS.items()
    }
    s = ba.Sample()
    s.addLayer(ba.Layer(ba.Vacuum()))
    for name, d in layers_top_down(p):
        s.addLayer(ba.Layer(mats[name], d * A, rough()))
    s.addLayer(ba.Layer(mats["Si"], rough()))  # substrate
    return s


def specular(p: FeSiParams, a_min: float = 0.05, a_max: float = 4.0, npts: int = 400):
    """Return (q_z in 1/Å, reflectivity)."""
    ba = _ba()
    scan = ba.AlphaScan(npts, a_min * ba.deg, a_max * ba.deg)
    scan.setWavelength(WAVELENGTH * ba.angstrom)
    r = ba.SpecularSimulation(scan, build_sample(p)).simulate()
    a_i = np.degrees(np.array(r.xCenters()))
    return 4 * np.pi / WAVELENGTH * np.sin(np.radians(a_i)), np.array(r.intensities())


def offspec(p: FeSiParams, n: int = 100, a_max: float = 4.0):
    """Return (alpha_i deg, alpha_f deg, I) with I shaped (n_af, n_ai)."""
    ba = _ba()
    scan = ba.AlphaScan(n, 0.1 * ba.deg, a_max * ba.deg)
    scan.setWavelength(WAVELENGTH * ba.angstrom)
    scan.setIntensity(1.0)
    det = ba.OffspecDetector(n, 0.05 * ba.deg, a_max * ba.deg, -1 * ba.deg, 1 * ba.deg)
    r = ba.OffspecSimulation(scan, build_sample(p), det).simulate()
    return (
        np.degrees(np.array(r.xCenters())),
        np.degrees(np.array(r.yCenters())),
        np.array(r.intensities()),
    )


def sample_3d(
    p: FeSiParams,
    size_nm: float = 100.0,
    seed: int = 0,
    filename: str | None = None,
    **view,
):
    """3D view of one random realisation of the stack (BornAgain's VTK viewer).

    With filename: export a PNG headlessly. Without: open an interactive window
    in a separate process. size_nm is the lateral patch side in nm (1 nm = 10 Å).
    Drawn at true scale, so small sigma looks nearly flat on a large patch.
    """
    ba = _ba()
    return ba.showSample3D(build_sample(p), sample_size=size_nm, seed=seed, filename=filename, **view)


def vtk_window(
    p: FeSiParams,
    size_nm: float = 100.0,
    seed: int = 0,
    res: int = 128,
    zscale: float = 1.0,
    beams: bool = True,
    opacity: float = 0.5,
    azimuth: float = 45.0,
    elevation: float = 30.0,
    window_size: tuple[int, int] = (900, 600),
):
    """A vtkRenderWindow that matches BornAgain's own 3D window (for Panel's VTK pane).

    Reuses BornAgain's layer-slab drawing (ba_view3d._add_layer, same scaling,
    materials, substrate block, beam arrows and camera as showSample3D), so the
    browser view and the native window agree. zscale > 1 stretches the vertical
    axis for visibility (1 = true proportions). Uses BornAgain's private
    ba_view3d helpers, pinned to 25.x.
    """
    _ba()
    import math

    import vtkmodules.all as vtk
    from bornagain import ba_view3d as bv

    scene = bv._buildScene3D(build_sample(p), size_nm / 2.0, seed, int(res))
    scale = bv._DISPLAY_R / scene.lateral_half_extent
    view_half = bv._DISPLAY_R
    shown = [(i, ld) for i, ld in enumerate(scene.layers) if not (i == 0 and ld.semi_infinite)]

    ren = vtk.vtkRenderer()
    ren.SetBackground(1.0, 1.0, 1.0)
    for pos, (i, ld) in enumerate(shown):
        bottom = bv._layer_top_roughness(scene.layers[i + 1]) if i + 1 < len(scene.layers) else None
        bv._add_layer(ren, vtk, ld, scale, view_half, bottom, draw_bottom=pos + 1 == len(shown))
    for actor in ren.GetActors():
        if zscale != 1.0:
            actor.SetScale(1.0, 1.0, float(zscale))
        # BornAgain's native 0.3 opacity washes out in the browser viewer
        actor.GetProperty().SetOpacity(float(opacity))

    bounds = ren.ComputeVisiblePropBounds()
    z_min, z_max = bounds[4:6] if bounds[4] <= bounds[5] else (0.0, 0.0)
    if beams:
        bv._add_beams(ren, vtk, view_half, bv._beam_endpoints(view_half, z_max))

    win = vtk.vtkRenderWindow()
    win.AddRenderer(ren)
    win.SetSize(*window_size)
    win.OffScreenRenderingOn()

    # same camera framing as BornAgain's _show_scene
    z_mid = (z_min + z_max) / 2.0
    view_angle = math.radians(30)
    aspect = window_size[0] / max(window_size[1], 1)
    half_angle = min(view_angle / 2, math.atan(aspect * math.tan(view_angle / 2)))
    radius = math.sqrt((2 * view_half) ** 2 + (2 * view_half) ** 2 + (z_max - z_min) ** 2) / 2
    dist = radius / max(math.sin(half_angle), 1e-6) * 1.05
    cam = ren.GetActiveCamera()
    cam.SetViewAngle(math.degrees(view_angle))
    cam.SetFocalPoint(0.0, 0.0, z_mid)
    cam.SetPosition(*bv._camera_position(dist, z_mid, azimuth, elevation))
    cam.SetViewUp(0, 0, 1)
    cam.OrthogonalizeViewUp()
    ren.ResetCamera()  # keep the direction, re-fit distance (the browser pane ignores ours)
    cam.Zoom(1.1)
    return win
