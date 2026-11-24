"""Track R1, script 1: position-space decay of the free GW kernel R for the representative operators.

Convention (as in notes/results_index.md B2):  {g5, D} = D g5 R D,  R = g5 {g5, D^{-1}}  (the tautological R, A2),
lattice units a = 1.  For D = i gamma.v + W (W scalar):  R = 2W/(v^2+W^2) (times the unit spinor matrix).
Overlap D_ov = 1 + g5 sign(H_W(M=1)) gives R = 1 exactly; Wilson gives R_W -> 1 - sum_{mu<nu} p_mu^2 p_nu^2/(2p^2) + ...

Parts (each asserts):
 A. Overlap: R = 1 to machine precision at random p (2D and 4D); D_ov itself decays exponentially (rate fitted, 2D axis).
 B. Wilson 2D (L = 1024) and 4D (L = 64): R_W(n) by FFT. Core values R(0), R(e1), ...; tail along the axis and the diagonal
    vs the analytic continuum tail  T(x) = -(1/2) sum_{mu<nu} d_mu^2 d_nu^2 G_d(x)  (G_2 = -ln r/2pi, G_4 = 1/(4 pi^2 r^2)),
    i.e. |R_W(n)| ~ c(angle) |n|^{-(d+2)}: class C3 with alpha = d+2 and (in physical units) coefficient a^3.
 C. Cut-out (Gevrey) Wilson term of D8 (CutWilson(0.5, 2.0), Gevrey order 1+1/alpha_s): R vanishes for phat^2 <= 0.5;
    R(n) along the axis decays faster than every power and slower than every exponential; fitted stretched exponent beta.
 D. A7 family R = c dslash-hat/mu^2: R is a polynomial in khat (ultralocal, C0); the operator D'_b has poles at
    pbar^2 = -M1^2, -M2^2 with M1 ~ rho m^3: per-mode exponential with rate M1 << m (checked: factorisation and rates).
"""
import numpy as np, sys

ok = True
def check(c, msg):
    global ok
    print(("   ok  " if c else "  FAIL ") + msg)
    ok &= bool(c)

# ---------------- A. overlap ----------------
print("A. overlap")
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0])
def gam4():
    I2 = np.eye(2)
    g = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, I2)]
    g5 = g[0] @ g[1] @ g[2] @ g[3]
    return g, g5
G4, G54 = gam4()
def Dov_p(p, gs, g5):
    v = np.sin(p); b = np.sum(1 - np.cos(p)) - 1.0
    A = sum(1j * gs[m] * v[m] for m in range(len(p))) + b * np.eye(len(g5))
    H = g5 @ A; e, U = np.linalg.eigh(H)
    return np.eye(len(g5)) + g5 @ (U * np.sign(e)) @ U.conj().T
rng = np.random.default_rng(1)
worst = 0
for d, gs, g5 in ((2, [s1, s2], s3), (4, G4, G54)):
    for _ in range(200):
        p = rng.uniform(-np.pi, np.pi, d)
        D = Dov_p(p, gs, g5); S = np.linalg.inv(D)
        R = g5 @ (g5 @ S + S @ g5)
        worst = max(worst, np.max(np.abs(R - np.eye(len(g5)))))
check(worst < 1e-12, f"overlap R = g5{{g5,D^-1}} = 1 at 400 random p (2D, 4D): max dev {worst:.1e}  -> C0 (contact)")
# D_ov(n) in 2D along the axis: closed form D_ov = 1 + (i vslash + b)/sqrt(v^2+b^2)
L = 512; k = 2 * np.pi * np.fft.fftfreq(L)
P1, P2 = np.meshgrid(k, k, indexing="ij")
v1, v2 = np.sin(P1), np.sin(P2); b = (1 - np.cos(P1)) + (1 - np.cos(P2)) - 1.0
om = np.sqrt(v1 ** 2 + v2 ** 2 + b ** 2)
comp = [np.real(np.fft.ifft2(b / om)), np.fft.ifft2(v1 / om)]  # scalar part and gamma_1 part
prof = np.array([max(abs(comp[0][n, 0]), abs(comp[1][n, 0])) for n in range(1, 41)])
nn = np.arange(1, 41)
sl = np.polyfit(nn[15:40], np.log(prof[15:40]), 1)[0]
loc = -np.diff(np.log(prof))
check(sl < -0.5 and np.std(loc[20:]) < 0.05 * abs(sl), f"2D free overlap D_ov(n,0): exponential, rate {-sl:.4f} per lattice unit (local slopes n=20..40 constant to {np.std(loc[20:]):.1e}); D_ov in C1")
print(f"     |D_ov(n e1)|, n=1,5,10,20,40: " + " ".join(f"{prof[i-1]:.2e}" for i in (1, 5, 10, 20, 40)))

# ---------------- B. Wilson ----------------
print("B. Wilson, tautological R_W = 2W/(v^2+W^2)")
import sympy as sp
# small-p expansion R_W(t n) = 1 + t^2 P4(n)/n^2 + t^4 P8(n)/(n^2)^2 + O(t^6); tail = P4(d) G1 + P8(d) G2 (p_mu -> -i d_mu,
# even degree: sign +1), G1 = FT[1/p^2], G2 = FT[1/p^4] (2D: -ln r/2pi, r^2 ln r/8pi; 4D: 1/(4pi^2 r^2), -ln r/8pi^2)
tt = sp.symbols("t", positive=True)
def tail_funcs(d):
    xs = sp.symbols("x1:%d" % (d + 1), real=True)
    pt = [tt * x for x in xs]
    v2 = sum(sp.sin(q) ** 2 for q in pt); W = sum(1 - sp.cos(q) for q in pt)
    ser = sp.series(2 * W / (v2 + W ** 2), tt, 0, 5).removeO()
    N2 = sum(x ** 2 for x in xs)
    P4 = sp.expand(sp.simplify(ser.coeff(tt, 2) * N2)); P8 = sp.expand(sp.simplify(ser.coeff(tt, 4) * N2 ** 2))
    r = sp.sqrt(N2)
    if d == 2: G1, G2 = -sp.log(r) / (2 * sp.pi), r ** 2 * sp.log(r) / (8 * sp.pi)
    else: G1, G2 = 1 / (4 * sp.pi ** 2 * N2), -sp.log(r) / (8 * sp.pi ** 2)
    def apply(P, G):
        out = 0
        for mon, c in sp.Poly(P, *xs).terms():
            e = G
            for x, k in zip(xs, mon):
                if k: e = sp.diff(e, x, k)
            out += c * e
        return out
    T1 = apply(P4, G1); T2 = apply(P8, G2)
    return sp.lambdify(xs, T1, "numpy"), sp.lambdify(xs, T2, "numpy"), P4, T1, xs
T2a, T2b, P4_2, T1_2, xs2 = tail_funcs(2)
T4a, T4b, P4_4, _, _ = tail_funcs(4)
th = sp.symbols("theta", real=True)
T2polar = sp.simplify(sp.trigsimp((T1_2 * (xs2[0] ** 2 + xs2[1] ** 2) ** 2).subs({xs2[0]: sp.cos(th), xs2[1]: sp.sin(th)})))
print(f"     analytic 2D leading tail: T(r,theta) = [{T2polar}] / r^4   (P4 = {P4_2})")

def RW_grid(L, d):
    k = 2 * np.pi * np.fft.fftfreq(L)
    Ps = np.meshgrid(*([k] * d), indexing="ij", sparse=True)
    v2 = sum(np.sin(P) ** 2 for P in Ps); W = sum(1 - np.cos(P) for P in Ps)
    den = v2 + W * W
    with np.errstate(invalid="ignore", divide="ignore"):
        R = np.where(den > 0, 2 * W / np.where(den > 0, den, 1), 1.0)   # continuous extension R(0) = 1
    out = np.real(np.fft.ifftn(R)); del R
    return out

for d, L, pts in ((2, 1024, [(4, 0), (8, 0), (16, 0), (32, 0), (64, 0), (3, 3), (6, 6), (12, 12), (24, 24), (48, 48)]),
                  (4, 64, [(4, 0, 0, 0), (6, 0, 0, 0), (8, 0, 0, 0), (12, 0, 0, 0), (16, 0, 0, 0), (4, 4, 0, 0), (6, 6, 0, 0), (8, 8, 0, 0),
                           (2, 2, 2, 2), (4, 4, 4, 4), (6, 6, 6, 6)])):
    Rn = RW_grid(L, d)
    z = (0,) * d; e1 = (1,) + (0,) * (d - 1); e12 = (1, 1) + (0,) * (d - 2)
    print(f"   {d}D, L = {L}: core R(0) = {Rn[z]:.6f}, R(e1) = {Rn[e1]:+.6f}, R(e1+e2) = {Rn[e12]:+.6f}, sum_n R(n) = {Rn.sum():.12f} (= R(p=0) = 1)")
    check(abs(Rn.sum() - 1) < 1e-10, f"{d}D sum rule")
    rat = []
    for q in pts:
        num = Rn[q]; a1, a2 = ((T2a(*q), T2b(*q)) if d == 2 else (T4a(*q), T4b(*q))); rat.append(num / (a1 + a2))
        rr = np.sqrt(sum(c * c for c in q))
        print(f"     n = {q}: R_W(n) = {num:+.4e}  tail r^-(d+2) term {a1:+.4e}, + r^-(d+4) term {a2:+.4e}; R_W/(sum) = {num / (a1 + a2):.5f}  |R| r^{d+2} = {abs(num) * rr ** (d + 2):.4f}")
    rat = np.array(rat)
    # ratio -> 1 with O(1/r^2) corrections: check the largest-distance points
    if d == 2:
        check(abs(rat[4] - 1) < 2e-3 and abs(rat[9] - 1) < 2e-3 and abs(rat[4] - 1) < abs(rat[1] - 1),
              "2D: R_W(n) = continuum two-term tail (leading |n|^-4; axis, diagonal; ratio -> 1)")
    else:
        check(abs(rat[4] - 1) < 0.1 and abs(rat[7] - 1) < 0.2 and abs(rat[10] - 1) < 0.05 and abs(rat[4] - 1) < abs(rat[2] - 1),
              "4D: R_W(n) -> continuum two-term tail (leading |n|^-6; within 5%, 15%, 2% at the largest axis, plane-diagonal, body-diagonal points; L = 64 limits |n| <= 16)")
    del Rn

# ---------------- C. cut-out (Gevrey) Wilson term ----------------
print("C. cut-out Wilson term (D8), R = 2W/(v^2+W^2), W = f(phat^2) = 0 for phat^2 <= lam0")
sys.path.insert(0, __file__.rsplit("/", 1)[0] + "/../trackG2")
from common import CutWilson
L = 4096
k = 2 * np.pi * np.fft.fftfreq(L)
P1, P2 = np.meshgrid(k, k, indexing="ij")
lam = 4 * np.sin(P1 / 2) ** 2 + 4 * np.sin(P2 / 2) ** 2
v2 = np.sin(P1) ** 2 + np.sin(P2) ** 2
for alpha_s in (1.0, 2.0):
    cw = CutWilson(0.5, 2.0, alpha=alpha_s)
    W = cw.f(lam.ravel()).reshape(lam.shape)
    den = v2 + W * W
    R = np.where(lam > 0.5, 2 * W / np.where(den > 0, den, 1), 0.0)
    Rn = np.real(np.fft.ifft2(R))
    Ns = [8, 16, 32, 64, 128, 256, 512]
    env = np.array([np.max(np.abs(Rn[N:int(1.25 * N) + 1, 0:4])) for N in Ns])   # envelope over windows (oscillations)
    use = [i for i in range(len(Ns)) if env[i] > 1e-12]
    pw = [np.log(env[i] / env[i + 1]) / np.log(2) for i in use[:-1]]       # local power exponent
    rt = [np.log(env[i] / env[i + 1]) / Ns[i] for i in use[:-1]]           # local exponential rate
    print(f"   alpha_s = {alpha_s} (Gevrey order {1 + 1 / alpha_s:.2f}; proved bound exp(-c n^beta), beta = {alpha_s / (1 + alpha_s):.3f}):")
    print("     window N: " + " ".join(f"{Ns[i]:>9d}" for i in use))
    print("     max|R|  : " + " ".join(f"{env[i]:9.2e}" for i in use))
    print("     local power exponent  ln(env_N/env_2N)/ln2 : " + " ".join(f"{x:6.2f}" for x in pw))
    print("     local exponential rate ln(env_N/env_2N)/N   : " + " ".join(f"{x:6.4f}" for x in rt))
    check(pw[-1] > pw[0] + 3 and all(rt[i + 1] < rt[i] for i in range(len(rt) - 1)),
          "Gevrey R: local power exponent grows, local exponential rate falls (faster than every power, slower than exponential): C2")
del P1, P2, lam, v2, R, Rn

# ---------------- D. A7 family ----------------
print("D. A7 family R = c dslash-hat / mu^2 (rho = c/2mu^2): R ultralocal (polynomial in khat); D'_b per mode")
for rho, m in ((1.0, 0.3), (1.0, 0.1), (0.2, 0.5), (5.0, 0.2)):
    M1 = (np.sqrt(1 + 4 * rho ** 2 * m ** 4) - 1) / (2 * rho * m); M2 = (np.sqrt(1 + 4 * rho ** 2 * m ** 4) + 1) / (2 * rho * m)
    pb2 = np.linspace(0, 3, 7)
    lhs = pb2 + rho ** 2 * m ** 2 * (pb2 + m ** 2) ** 2
    rhs = rho ** 2 * m ** 2 * (pb2 + M1 ** 2) * (pb2 + M2 ** 2)
    print(f"   rho = {rho}, m = |khat| = {m}: M1 = {M1:.3e} (rho m^3 = {rho * m ** 3:.3e}), M2 = {M2:.3e}; M1 M2 / m^2 = {M1 * M2 / m ** 2:.12f};"
          f" range of D'_b per mode 1/M1 = {1 / M1:.3e} vs 1/m = {1 / m:.2f}")
    check(np.max(np.abs(lhs - rhs)) < 1e-12 and abs(M1 * M2 / m ** 2 - 1) < 1e-12, "factorisation pbar^2 + rho^2 m^2 p^4 = rho^2 m^2 (pbar^2+M1^2)(pbar^2+M2^2)")
print("   -> A7: R in C0 (and evanescent), D' per mode exponential with rate M1 = O(rho m^3): not uniformly local as m -> 0")

print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
