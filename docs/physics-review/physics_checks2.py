import sys
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from xray_scattering.sim.forward import simulate_measurement
from xray_scattering.sim.params import SurfaceParams, MeasureParams
from xray_scattering.sim.surface import generate_surface
from xray_scattering.sim.correlations import C_capillary, correlation_function
np.set_printoptions(precision=4, suppress=True, linewidth=140)
k = 2*np.pi/1.54
sp = SurfaceParams(); surf = generate_surface(sp)

print("[M] default rocking scan: q-range vs 1/xi and R-grid")
base = MeasureParams(scan="rocking", noise=0.0)
d = simulate_measurement(surf, base)
qx = d.x
print(f" qx range: {qx.min():.5f} .. {qx.max():.5f} 1/A ; 2*pi/xi = {2*np.pi/sp.xi:.4f} ; 1/xi={1/sp.xi:.4f}")
Rmax = max(6*sp.xi, 0.45*sp.L)
print(f" Hankel R-grid Rmax={Rmax:.0f} A -> smallest resolvable q ~ pi/Rmax = {np.pi/Rmax:.4f} 1/A ; scan max |qx| = {np.abs(qx).max():.5f}")
print(f" fraction of scan below pi/Rmax: {np.mean(np.abs(qx)<np.pi/Rmax):.2f}")

print("\n[N] what shapes the default rocking curve? (normalised I)")
for fp in (True, False):
    for dq in (0.002, 0.0):
        m = MeasureParams(scan="rocking", noise=0.0, footprint=fp, dq=dq)
        dd = simulate_measurement(surf, m)
        I = dd.intensity
        print(f" footprint={fp!s:5} dq={dq:<6}: I(max)/I(min) = {I.max()/I.min():.3f}  I at ends/centre = {I[0]:.3f}, {I[len(I)//2]:.3f}, {I[-1]:.3f}")
al = np.radians(0.55)+np.radians(np.array([-0.45,0,0.45]))
print(" 1/sin(alpha) at the 3 points:", 1/np.sin(al), " ratio max/min =", (1/np.sin(al)).max()/(1/np.sin(al)).min())

print("\n[O] same rocking geometry with a q-range that can actually see xi=40 A")
print(" To reach q_par ~ 2pi/xi = 0.157 1/A in-plane (GISAXS 2theta_f) needs 2theta_f ~ q/k =", np.degrees(0.157/k), "deg")
print(" Coplanar rocking at alpha=0.55deg reaches only", k*(np.cos(np.radians(0.1))-np.cos(np.radians(1.0))), "1/A")

print("\n[P] validity of the DWBA (review 5.4.6): need k_iz*sigma<<1 and xi*k_iz^2/k0<<1")
for a_deg, sg, xi in [(0.55,5,40),(0.55,12,120),(1.2,12,120),(0.15,5,40)]:
    kz = k*np.sin(np.radians(a_deg))
    print(f" alpha={a_deg:4.2f} sigma={sg:4.1f} xi={xi:5.0f}: k_iz*sigma={kz*sg:.3f}   xi*k_iz^2/k0={xi*kz**2/k:.4f}")
print(" qmap UI range qz up to 0.22 -> k_z=qz/2: k_z*sigma(12A) =", 0.11*12)

print("\n[Q] capillary family: check g(R) ~ B ln(R/a) and scaling of C(0)")
R = np.array([1.0,2,4,8,16,32,64,128])
C,s2 = C_capillary(R, 8.0, 80.0, 1.0)
g = 2*s2 - 2*C
print(" g(R) :", g, "\n B*ln(1+R) :", 8*np.log(1+R))
print(" capillary-wave theory: g(R) = (kT/(pi*gamma)) ln(R/a); eta = qz^2 kT/(2 pi gamma) -> app B is an unphysical free knob (no kT/gamma)")
Cs = correlation_function("capillary", np.array([0.0, 40.0, 80.0, 200.0]), 5.0, 40.0, 0.5)
print(" C(R) rescaled to sigma=5:", Cs, "(note: sigma and B are not independent in real capillary physics)")
