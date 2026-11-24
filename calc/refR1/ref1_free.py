"""Referee R1, script 1 (independent of calc/trackR1; no imports from it).
 A. Free Wilson R_W(p) = 2W/(v^2+W^2) (r=1), position-space kernel by FFT: 2D L=1024, 4D L=L4 (argv).
    Tail test: n^4 R(n e1) -> 3/(2 pi) (2D); n^6 R(n e1) -> 12/pi^2 (4D, axis: 2 sum n^4/|n|^4 - 1 = 1);
    and 2D diagonal-ish direction to see the cos 4 theta.
 B. BMHV per-mode kernel: mode sum over 1 extra dimension of -2i khat-slash muK1(mu r)/(4pi^2 r) vs the d=5 kernel
    Gamma(5/2) xhat/(pi^{5/2}|x|^5)   (scalar coefficient of gamma-hat).
 C. Chiu family free continuum limit |D'(p) - D_ov(p)|/|p| for r = 1 + 1/(2 sqrt s) and r = 1 + 1/(4 s).
"""
import sys
import numpy as np
from scipy import integrate, special

L4 = int(sys.argv[1]) if len(sys.argv) > 1 else 48
print("A. free Wilson R kernel")
L = 1024
p = 2 * np.pi * np.fft.fftfreq(L)
W = (1 - np.cos(p))[:, None] + (1 - np.cos(p))[None, :]
v2 = (np.sin(p) ** 2)[:, None] + (np.sin(p) ** 2)[None, :]
den = v2 + W * W
den[0, 0] = 1.0
R = 2 * W / den
R[0, 0] = 1.0                       # limit p -> 0
Rn = np.real(np.fft.ifft2(R))
print(f"   2D: R(0) = {Rn[0,0]:.4f},  sum_n R(n) = {Rn.sum():.6f}")
for n in (8, 16, 32, 64):
    print(f"   2D axis n={n:3d}: n^4 R = {n**4*Rn[n,0]:.5f}   (3/2pi = {3/(2*np.pi):.5f});"
          f"  diag (n,n): |n|^4 R = {(2*n*n)**2*Rn[n,n]:+.5f} (pred cos(pi) -> {-3/(2*np.pi):.5f})")
del R, W, v2, den, Rn

L = L4
p = 2 * np.pi * np.fft.fftfreq(L)
c1 = 1 - np.cos(p); s2 = np.sin(p) ** 2
sh = [(L, 1, 1, 1), (1, L, 1, 1), (1, 1, L, 1), (1, 1, 1, L)]
W = sum(c1.reshape(s) for s in sh)
v2 = sum(s2.reshape(s) for s in sh)
den = v2 + W * W
den[0, 0, 0, 0] = 1.0
R = 2 * W / den
del v2, den
R[0, 0, 0, 0] = 1.0
Rn = np.real(np.fft.ifftn(R))
del R, W
print(f"   4D L={L}: R(0) = {Rn[0,0,0,0]:.4f}, sum = {Rn.sum():.6f}")
for n in (4, 6, 8, 12, 16):
    pred = 12 / np.pi ** 2
    print(f"   4D axis n={n:2d}: n^6 R = {n**6*Rn[n,0,0,0]:.4f} (12/pi^2 = {pred:.4f});"
          f"  (n,n,0,0): |n|^6 R = {(2*n*n)**3*Rn[n,n,0,0]:+.4f} (pred 12(2*1/2-1)/pi^2 = 0)")
del Rn

print("B. BMHV per-mode kernel, mode sum at d = 5")
def mode_sum(r, xh):
    # (1/2pi) int dk (-2i k) e^{i k xh} |k| K1(|k| r)/(4 pi^2 r) = (2/pi) int_0^inf k^2 K1(k r) sin(k xh) dk /(4 pi^2 r)
    f = lambda k: k * k * special.k1(k * r) * np.sin(k * xh)
    val, err = integrate.quad(f, 0, 60 / r, limit=400)
    return (2 / np.pi) * val / (4 * np.pi ** 2 * r)
for r, xh in ((1.0, 0.5), (1.0, 2.0), (0.3, 1.0)):
    ms = mode_sum(r, xh)
    pred = special.gamma(2.5) / np.pi ** 2.5 * xh / (r * r + xh * xh) ** 2.5
    print(f"   rbar={r}, xhat={xh}: mode sum {ms:.10e}  d=5 kernel {pred:.10e}  rel {abs(ms/pred-1):.1e}")
# L1 norm of mu K1(mu r)/(4 pi^2 r) in 4D = 1/mu^2
for mu in (0.5, 2.0):
    val, _ = integrate.quad(lambda r: 2 * np.pi ** 2 * r ** 3 * mu * special.k1(mu * r) / (4 * np.pi ** 2 * r), 0, np.inf)
    print(f"   mu={mu}: int d^4x muK1/(4pi^2 r) = {val:.8f}  vs 1/mu^2 = {1/mu**2:.8f}")

print("C. Chiu family free continuum limit")
s1 = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); I2 = np.eye(2)
def Dov(pp):
    W = np.sum(1 - np.cos(pp)); v = np.sin(pp)
    A = (W - 1) * I2 + 1j * (v[0] * s1 + v[1] * sy)
    return I2 + A / np.sqrt((W - 1) ** 2 + v @ v)
for name, rf in (("C3u 1+1/(2sqrt s)", lambda s: 1 + 1 / (2 * np.sqrt(s))), ("C5' 1+1/(4s)", lambda s: 1 + 1 / (4 * s)),
                 ("C3s 1+sqrt(s)/2", lambda s: 1 + np.sqrt(s) / 2)):
    out = []
    for t in (1e-2, 1e-3, 1e-4):
        pp = t * np.array([1.0, 0.6]); s = np.sum(4 * np.sin(pp / 2) ** 2)
        D0 = Dov(pp); X = (rf(s) - 1) / 2
        Dp = np.linalg.inv(np.linalg.inv(D0) + X * I2)
        out.append(np.linalg.norm(Dp - D0, 2) / np.linalg.norm(pp))
    print(f"   {name:20s}: |D'-Dov|/|p| at t=1e-2,1e-3,1e-4: " + "  ".join(f"{o:.4f}" for o in out))
print("   analytic C3u limit (X = 1/(4|p|)): |(-i nslash + 4)/17| =", np.sqrt(17) / 17)
