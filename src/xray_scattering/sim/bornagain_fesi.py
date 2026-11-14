"""BornAgain Fe/Si multilayer: specular and off-specular (optional dependency).

BornAgain 25 is native code with no macOS wheels on PyPI, so it is imported
lazily and every public function raises BornAgainUnavailable if it is missing.
Call available() first. See explorations/README.md section 7 for the build.

ILLUSTRATIVE layer values (approximate Cu K-alpha delta/beta for Fe and Si,
made-up thicknesses). Not a real sample.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass

import numpy as np

WAVELENGTH = 1.54  # Å (Cu K-alpha); fixed so the delta/beta below stay valid
FE = {"delta": 2.2e-5, "beta": 3.0e-6, "color": (0.90, 0.10, 0.05)}
SI = {"delta": 7.6e-6, "beta": 1.8e-7, "color": (0.05, 0.30, 0.95)}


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


@dataclass(frozen=True)
class FeSiParams:
    sigma: float = 5.0  # rms roughness on every interface, Å
    hurst: float = 0.5
    eta_x: float = 1000.0  # in-plane correlation length, Å
    eta_z: float = 1e5  # out-of-plane cross-correlation length, Å (huge = conformal)
    n_bilayers: int = 10
    d_fe: float = 40.0  # Å
    d_si: float = 60.0  # Å

    @property
    def period(self) -> float:
        return self.d_fe + self.d_si


def bragg_alpha(p: FeSiParams, order: int = 1) -> float:
    """Grazing angle (deg) of the m-th Bragg sheet, ignoring refraction."""
    return float(np.degrees(np.arcsin(order * WAVELENGTH / (2 * p.period))))


def build_sample(p: FeSiParams):
    """Vacuum / [Fe, Si] x n / Si substrate. A layer's roughness is its top interface."""
    ba = _ba()
    A = ba.angstrom
    transient = ba.ErfTransient()
    cross = ba.CommonDepthCrosscorrelation(p.eta_z * A)

    def rough():
        return ba.Roughness(
            ba.SelfAffineFractalModel(p.sigma * A, p.hurst, p.eta_x * A, 0.5), transient, cross
        )

    def mat(name, d):
        return ba.RefractiveMaterial(name, d["color"], d["delta"], d["beta"])

    s = ba.Sample()
    s.addLayer(ba.Layer(ba.Vacuum()))
    for _ in range(int(p.n_bilayers)):
        s.addLayer(ba.Layer(mat("Fe", FE), p.d_fe * A, rough()))
        s.addLayer(ba.Layer(mat("Si", SI), p.d_si * A, rough()))
    s.addLayer(ba.Layer(mat("Si", SI), rough()))  # substrate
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
