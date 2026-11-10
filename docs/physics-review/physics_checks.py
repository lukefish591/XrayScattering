"""Independent numerical checks of the xray-scattering sim against closed forms."""
import sys
import numpy as np

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from scipy.special import j0
from xray_scattering.sim.hankel import hankel0, cosine_taper
from xray_scattering.sim.correlations import correlation_function, C_self_affine
from xray_scattering.sim.forward import (
    fresnel_rt, simulate_measurement, specular_dw, born_s_diff,
)
from xray_scattering.sim.params import SurfaceParams, MeasureParams
from xray_scattering.sim.surface import generate_surface, generate_field
from xray_scattering.sim.analysis import empirical_correlation, fit_self_affine, analyse, fit_line_from_measurement

np.set_printoptions(precision=4, suppress=True, linewidth=140)
lam = 1.54
k = 2 * np.pi / lam
print(f"k = {k:.4f} 1/A")

# ---------------------------------------------------------------- A: hankel
print("\n[A] hankel0 vs analytic Gaussian  int R dR J0(qR) exp(-R^2/xi^2) = xi^2/2 exp(-q^2 xi^2/4)")
xi = 40.0
Rmax = max(6 * xi, 0.45 * 384)
R = np.linspace(0, Rmax, 640)
q = np.array([0.0, 0.01, 0.03, 0.06, 0.1])
num = hankel0(q, R, np.exp(-(R / xi) ** 2) * cosine_taper(R, Rmax))
ana = xi**2 / 2 * np.exp(-q**2 * xi**2 / 4)
print(" q   :", q)
print(" rel err:", np.abs(num / ana - 1))

print("[A2] stretched exp h=0.5: int R dR J0(qR) exp(-R/xi) = xi^2/(1+q^2 xi^2)^1.5")
q = np.array([0.0, 0.01, 0.03, 0.06, 0.1, 0.2])
num = hankel0(q, R, np.exp(-R / xi) * cosine_taper(R, Rmax))
ana = xi**2 / (1 + q**2 * xi**2) ** 1.5
print(" rel err:", np.abs(num / ana - 1))
print(" (tail check: expect q^-3 = q^-(2+2H), H=0.5)")

# ------------------------------------------------- B: Born kernel linear limit
print("\n[B] Born kernel -> qz^2 * C~(q) for qz*sigma << 1")
sigma, xi, h = 5.0, 40.0, 0.5
C = C_self_affine(R, sigma, xi, h) * cosine_taper(R, Rmax)
qpar = np.array([0.01, 0.05, 0.1])
for qz in (0.01, 0.05, 0.2):
    kern = np.exp(qz**2 * C) - 1
    full = hankel0(qpar, R, kern)
    lin = qz**2 * hankel0(qpar, R, C)
    print(f" qz={qz}: qz*sigma={qz*sigma:.2f}  full/linear = {full/lin}")

# --------------------------------------------------------------- D: Fresnel
print("\n[D] Fresnel: delta=6.3e-6")
dn, bn = 6.3e-6, 8.5e-8
n = 1 - dn + 1j * bn
ac = np.sqrt(2 * dn)
print(f" alpha_c = {ac*1e3:.3f} mrad = {np.degrees(ac):.4f} deg")
a = np.array([0.2 * ac, 0.99 * ac, ac, 1.5 * ac, 5 * ac, 20 * ac])
Rr, Tt, _ = fresnel_rt(a, n)
print(" alpha/ac   :", a / ac)
print(" |R|^2      :", np.abs(Rr) ** 2)
print(" |T|^2      :", np.abs(Tt) ** 2, "(non-absorbing max = 4 at alpha_c)")
print(" asympt (ac/2a)^4 for |R|^2:", (ac / (2 * a)) ** 4)
a2 = np.array([ac])
_, Tn, _ = fresnel_rt(a2, 1 - dn + 0j)
print(" |T|^2 at ac, beta=0:", np.abs(Tn) ** 2)

# --------------------------------------- E: rocking geometry / q mapping
print("\n[E] rocking geometry: alpha=0.55deg, off in [-0.45,0.45]")
a0 = np.radians(0.55)
off = np.radians(np.array([-0.45, 0.0, 0.45]))
al, be = a0 + off, a0 - off
qx = k * (np.cos(be) - np.cos(al)); qz = k * (np.sin(al) + np.sin(be))
print(" qx:", qx, " qz:", qz, " specular qz=2k sin(a)=", 2 * k * np.sin(a0))
print(" small-angle check qx ~ k(al^2-be^2)/2 =", k * (al**2 - be**2) / 2)

# ---------------------------------------- F: islands never reach the detector
print("\n[F] do islands affect the simulated detector?")
sp0 = SurfaceParams(islands=False)
sp1 = SurfaceParams(islands=True, phi=0.25, delta=12.0)
mp = MeasureParams()
d0 = simulate_measurement(generate_surface(sp0), mp)
d1 = simulate_measurement(generate_surface(sp1), mp)
print(" max |I(islands) - I(no islands)| =", float(np.max(np.abs(d0.intensity - d1.intensity))))
z0 = generate_surface(sp0).z; z1 = generate_surface(sp1).z
print(" heightmap rms no-islands / islands:", z0.std(), z1.std())

# ---------------------------------- G: coherence damping on C vs on kernel
print("\n[G] xi_coh damping: applied to C(R) (app) vs to kernel e^{qz^2 C}-1 (resolution FT)")
sigma, xi, h = 8.0, 40.0, 0.5
Rm = 2400.0
Rg = np.linspace(0, Rm, 3000)
C0 = C_self_affine(Rg, sigma, xi, h)
xic = 600.0
tap = cosine_taper(Rg, Rm)
qp = np.array([0.002, 0.01, 0.03])
for qz in (0.05, 0.1, 0.2):
    a_ = hankel0(qp, Rg, (np.exp(qz**2 * C0 * np.exp(-Rg / xic)) - 1) * tap)
    b_ = hankel0(qp, Rg, (np.exp(qz**2 * C0) - 1) * np.exp(-Rg / xic) * tap)
    print(f" qz={qz} qz*sigma={qz*sigma:.2f}: app/kernel-damped = {a_/b_}")

# ------------------------------------------- H: specular footprint factor
print("\n[H] specular: review Eq.116 R = (qc/2qz)^2 e^{-qz^2 s^2}; app adds /sin(alpha) if footprint")
mp_f = MeasureParams(scan="specular", footprint=True, dq=0.0, n_pts=5, qz_min=0.05, qz_max=0.2)
mp_n = MeasureParams(scan="specular", footprint=False, dq=0.0, n_pts=5, qz_min=0.05, qz_max=0.2)
s = generate_surface(SurfaceParams())
df, dnn = simulate_measurement(s, mp_f), simulate_measurement(s, mp_n)
print(" ratio footprint/no-footprint:", df.intensity / dnn.intensity, " (should be 1 for a large sample)")
print(" qz:", df.x)

# ------------------------------------ I: generator statistics over seeds
print("\n[I] FFT generator: ensemble C(R) vs target, 24 seeds, N=96, L=384, xi=40, h=0.5")
Cs = []
for sd in range(24):
    sp = SurfaceParams(seed=sd)
    sf = generate_surface(sp)
    rs, c = empirical_correlation(sf.z, sf.dx, nbins=12, rmax=150)
    Cs.append(c)
Cs = np.array(Cs)
tgt = C_self_affine(rs, 5.0, 40.0, 0.5)
print(" R       :", rs)
print(" target  :", tgt)
print(" mean emp:", Cs.mean(0))
print(" ratio   :", Cs.mean(0) / tgt)
# unconstrained variance (no rescale) to see what the rescale hides
def raw_var(seed):
    rng = np.random.default_rng(seed)
    N, dx = 96, 4.0
    x = (np.arange(N) - N // 2) * dx
    X, Y = np.meshgrid(x, x, indexing="ij"); Rr_ = np.hypot(X, Y)
    Ct = correlation_function("self-affine", Rr_, 5.0, 40.0, 0.5, 8.0, 80.0, 1.0)
    P = np.maximum(np.fft.fft2(np.fft.ifftshift(Ct)).real, 0)
    z = np.fft.ifft2(np.fft.fft2(np.fft.ifftshift(rng.normal(size=(N, N)))) * np.sqrt(P)).real
    return z.var(), Ct[N // 2, N // 2]
vs = np.array([raw_var(i)[0] for i in range(24)])
print(f" raw (unrescaled) variance / sigma^2: mean={vs.mean()/25:.3f}  spread(std)={vs.std()/25:.3f}  [rescale forces 1.000 each]")

# ------------------------------ J: fit identifiability and bias
print("\n[J] fit: default pipeline vs matched-model data")
sp = SurfaceParams()
surf = generate_surface(sp)
mp = MeasureParams()
line = fit_line_from_measurement(surf, mp)
an = analyse(surf, line.qpar, line.intensity, line.qz_ref)
print(" default (xi_coh=600, dq=0.002, footprint on):", {k_: tuple(round(x, 3) for x in v) for k_, v in an.fit.items()})
mp_ideal = MeasureParams(xi_coh=2000.0, dq=0.0, footprint=False, noise=0.0, rock_range_deg=0.45)
line2 = fit_line_from_measurement(surf, mp_ideal)
an2 = analyse(surf, line2.qpar, line2.intensity, line2.qz_ref)
print(" ideal   (xi_coh=2000, dq=0, no footprint):    ", {k_: tuple(round(x, 3) for x in v) for k_, v in an2.fit.items()})
print(" truth: sigma=5 xi=40 h=0.5; qz_ref=", line2.qz_ref, " qz*sigma=", line2.qz_ref * 5)
# sigma degeneracy: scale sigma, keep xi,h; compare normalised curves
from xray_scattering.sim.analysis import _model_sdiff
qs = np.linspace(0.001, 0.02, 40)
Rm2 = 6 * 40.0
m1 = _model_sdiff(qs, 5.0, 40.0, 0.5, 0.05, Rm2); m1 /= m1.max()
for s2 in (1.0, 3.0, 8.0, 12.0):
    m2 = _model_sdiff(qs, s2, 40.0, 0.5, 0.05, Rm2); m2 /= m2.max()
    print(f" max |norm curve(sigma={s2}) - norm curve(sigma=5)| at qz=0.05: {np.max(np.abs(m2-m1)):.4f}")

# ----------------------------- K: Yoneda / DWBA structure at fixed alpha_i
print("\n[K] Yoneda: at fixed alpha_i=0.4deg, |T(alpha_f)|^2 vs alpha_f")
af = np.radians(np.array([0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.5, 1.0]))
_, Tf, _ = fresnel_rt(af, 1 - dn + 1j * bn)
print(" alpha_f deg:", np.degrees(af))
print(" |T_f|^2    :", np.abs(Tf) ** 2, "(peak near alpha_c =", np.degrees(ac), "deg)")

# -------------------------- L: Nevot-Croce vs Debye-Waller
print("\n[L] Debye-Waller e^{-qz^2 s^2} vs Nevot-Croce e^{-qz qz1 s^2} (qz1 = 2 Re kz,1), sigma=5 A")
for adeg in (0.1, 0.2, 0.3, 0.5, 1.0):
    al_ = np.radians(adeg)
    kz0 = k * np.sin(al_)
    kz1 = k * np.sqrt(n**2 - np.cos(al_) ** 2 + 0j)
    kz1 = kz1 if kz1.imag >= 0 else -kz1
    DW = np.exp(-(2 * kz0) ** 2 * 25)
    NC = np.exp(-4 * kz0 * kz1.real * 25)
    print(f" alpha={adeg:4.1f} deg  2kz0*sigma={2*kz0*5:.2f}  DW={DW:.4f}  NC(real kz1)={NC:.4f}  ratio NC/DW={NC/DW:.3f}")
