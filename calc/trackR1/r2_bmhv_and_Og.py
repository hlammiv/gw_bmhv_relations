"""Track R1, script 2: BMHV R in position space (d-dimensional, 4D slice, per mode) and the gauged R at O(g)
for Wilson (2D, 4D) and for a BMHV mode.

Convention: R = g5{g5, D^{-1}}, {g5,D} = D g5 R D.  BMHV free: D = i pslash, R = -2i phat-slash / p^2 (A1).

 A. [P, sympy] G_d = Gamma(d/2-1)/(4 pi^{d/2} r^{d-2}) solves -Laplace G = delta (harmonic away from 0, unit flux) for symbolic d;
    hence R(x) = Gamma(d/2) xhat-slash / (pi^{d/2} |x|^d): homogeneous, |R| ~ |x|^{-(d-1)}, no scale, no a-suppression,
    not integrable at large |x| (R(p) ~ 1/|p| unbounded); R vanishes identically on the slice xhat = 0 (x != 0) and,
    being odd in xhat, integrates to zero against every test function of xbar alone (evanescent: class C4).
 B. Per mode (fixed khat, mu = |khat|, 4D xbar):  R(xbar; khat) = -2i khat-slash mu K1(mu r)/(4 pi^2 r):
    numerical Hankel transform vs closed form; decay rate mu (gap closing as khat -> 0); ||R(.;khat)||_{L1} = 2/mu -> infinity.
 C. Mode sum reconstructs the d-dim kernel: d = 5 (n = 1 hat direction), int dkhat/2pi e^{i khat xhat} R(xbar;khat) = 3 xhat/(4 pi^2 r^5).
 D. O(g) kernel R1(p',p) = -2 [S(p') V S(p)]_even:
    Wilson 2D and 4D: |R1(t e, p)| ~ 1/t as p' = t e -> 0 (singular: position-space tail |x'|^{-(d-1)}).
    BMHV mode (2D bar + 1 hat, 4x4 Clifford): R1 bounded as pbar' -> 0 at fixed khat; R1 = 0 at khat = 0; max over pbar' ~ 1/mu^2.
    Exact per-mode formula R_A(khat) = -2i khat-slash (-Dbar_A^2 + khat^2)^{-1} checked at O(g).
"""
import numpy as np, sys
import sympy as sp
import mpmath as mp

ok = True
def check(c, msg):
    global ok
    print(("   ok  " if c else "  FAIL ") + msg); ok &= bool(c)

# ---------------- A ----------------
print("A. d-dimensional BMHV R")
d, r = sp.symbols("d r", positive=True)
G = sp.gamma(d / 2 - 1) / (4 * sp.pi ** (d / 2) * r ** (d - 2))
lap = sp.simplify(sp.diff(G, r, 2) + (d - 1) / r * sp.diff(G, r))
flux = sp.simplify(-sp.diff(G, r) * 2 * sp.pi ** (d / 2) / sp.gamma(d / 2) * r ** (d - 1))
Gp = sp.simplify(sp.diff(G, r))
coef = sp.simplify(-2 * sp.I * (-sp.I) * Gp * r ** d / r)   # R = -2i gamma-hat_mu (-i d_mu G) = -2i (-i) G'(r) xhat_mu/r gamma-hat_mu
print(f"     radial Laplacian of G_d = {lap};  flux through S^(d-1) = {flux};  R(x) = [{sp.simplify(coef)}] * xhat-slash / r^d")
check(lap == 0 and sp.simplify(flux - 1) == 0 and sp.simplify(coef - sp.gamma(d / 2) / sp.pi ** (d / 2)) == 0, "G_d is the Green function for symbolic d; |R(x)| = Gamma(d/2)|xhat|/(pi^{d/2} r^d)")
print("     sign: FT[p_mu/p^2] = -i d_mu G = i Gamma(d/2) x_mu/(2 pi^{d/2} r^d), so R(x) = Gamma(d/2) xhat-slash/(pi^{d/2} r^d)")
# Large-|x| integrability: int d^dx |R| ~ int r^{d-1} r^{1-d} dr = linear divergence -> R(p) unbounded, ~ 1/|p| (homogeneous degree -1)
print("     |R| ~ r^{-(d-1)}: int d^dx |R| diverges linearly at large r <=> R(p) = -2i phat-slash/p^2 homogeneous of degree -1")

# ---------------- B ----------------
print("B. per mode, 4D xbar: R(xbar;khat) = -2i khat-slash * F_mu(r), F_mu(r) = mu K1(mu r)/(4 pi^2 r)")
mp.mp.dps = 20
def F_num(mu, rr):  # (1/(4 pi^2 r)) int_0^inf dp p^2 J1(p r)/(p^2+mu^2)  (4D radial FT); oscillatory, regularised by e^{-eps p}
    f = lambda p: p ** 2 * mp.besselj(1, p * rr) / (p ** 2 + mu ** 2)
    val = mp.quadosc(f, [0, mp.inf], omega=rr)
    return val / (4 * mp.pi ** 2 * rr)
worst = 0
for mu in (0.5, 0.1):
    for rr in (1.0, 5.0, 20.0):
        num = F_num(mu, rr); ana = mu * mp.besselk(1, mu * rr) / (4 * mp.pi ** 2 * rr)
        worst = max(worst, float(abs(num / ana - 1)))
        print(f"     mu = {mu}, r = {rr}: Hankel {float(num):.8e}  closed form {float(ana):.8e}")
check(worst < 1e-6, f"per-mode closed form (rel. dev {worst:.1e})")
for mu in (1.0, 0.3, 0.1, 0.03):
    rs = np.array([50, 60]) / mu
    Fv = [float(mu * mp.besselk(1, mu * x) / (4 * mp.pi ** 2 * x)) for x in rs]
    rate = -np.log(Fv[1] / Fv[0]) / (rs[1] - rs[0])
    # L1 norm in xbar: int d^4x F = R(pbar=0)/(2 mu)... with khat-slash: ||R||_1 = 2 mu * int d^4x F = 2 mu/mu^2 = 2/mu
    L1 = float(2 * mu * mp.quad(lambda x: 2 * mp.pi ** 2 * x ** 3 * mu * mp.besselk(1, mu * x) / (4 * mp.pi ** 2 * x), [0, mp.inf]))
    print(f"     mu = {mu}: asymptotic decay rate {rate:.4f} (-> mu, with r^-3/2 prefactor), ||R||_L1(xbar) = {L1:.4f} (2/mu = {2 / mu:.4f})")
    check(abs(rate / mu - 1) < 0.05 and abs(L1 * mu / 2 - 1) < 1e-8, f"mu = {mu}: rate ~ mu, L1 norm 2/mu")

# ---------------- C ----------------
print("C. mode sum, d = 5 (one hat direction): int dk/2pi e^{ik xhat} (-2i k) |k| K1(|k| rb)/(4 pi^2 rb) = 3 xhat/(4 pi^2 r^5)")
for rb, xh in ((1.0, 0.5), (2.0, 1.0), (0.7, 2.0)):
    # integrand odd in k: = (1/2pi) * 2 * int_0^inf dk sin(k xh) * 2 k * k K1(k rb)/(4 pi^2 rb)
    val = mp.quad(lambda k: 2 * mp.sin(k * xh) * 2 * k * k * mp.besselk(1, k * rb) / (4 * mp.pi ** 2 * rb), [0, mp.inf]) / (2 * mp.pi)
    rr = mp.sqrt(rb ** 2 + xh ** 2); ana = 3 * xh / (4 * mp.pi ** 2 * rr ** 5)
    print(f"     rbar = {rb}, xhat = {xh}: mode sum {float(val):.10e}  d=5 formula {float(ana):.10e}")
    check(abs(val / ana - 1) < 1e-10, "mode sum = d-dimensional kernel")

# ---------------- D. O(g) ----------------
print("D. gauged R at O(g): R1(p',p) = -2 [S(p') V S(p)]_even")
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0]); I2 = np.eye(2)
def even(X, g5): return (X + g5 @ X @ g5) / 2
def wilson_ops(d):
    if d == 2: gs, g5 = [s1, s2], s3
    else:
        gs = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, I2)]; g5 = gs[0] @ gs[1] @ gs[2] @ gs[3]
    n = len(g5)
    D = lambda p: sum(1j * gs[m] * np.sin(p[m]) for m in range(d)) + np.sum(1 - np.cos(p)) * np.eye(n)
    V = lambda mu, pp, p: 1j * gs[mu] * np.cos((pp[mu] + p[mu]) / 2) + np.sin((pp[mu] + p[mu]) / 2) * np.eye(n)
    return D, V, g5
rng = np.random.default_rng(7)
for d in (2, 4):
    D, V, g5 = wilson_ops(d)
    p = rng.uniform(-2.5, 2.5, d); e = rng.normal(size=d); e /= np.linalg.norm(e)
    vals = []
    for t in (1e-1, 1e-2, 1e-3, 1e-4):
        pp = t * e
        R1 = max(np.max(np.abs(-2 * even(np.linalg.inv(D(pp)) @ V(mu, pp, p) @ np.linalg.inv(D(p)), g5))) for mu in range(d))
        vals.append(R1 * t)
    print(f"   Wilson {d}D: t |R1(t e, p)| for t = 1e-1..1e-4: " + " ".join(f"{v:.5f}" for v in vals))
    check(abs(vals[-1] / vals[-2] - 1) < 1e-3 and vals[-1] > 0.01, f"Wilson {d}D: R1 ~ c/|p'| (c = {vals[-1]:.4f}): singular, position tail |x'|^-(d-1)")
    # restore a: D_phys = D_lat/a, S_phys = a S_lat, A_lat = a A_phys, V_phys = V_lat  =>  R1_phys = a^2 R1_lat, p'_phys = p'_lat/a
    #   =>  R1_phys |p'_phys| = a * (R1_lat |p'_lat|).  Evaluate at fixed physical P and p'_phys = 1e-3 e for a -> 0, and for two P.
    cs = {}
    for P in (np.array([0.8, -0.5, 0.3, 0.6][:d]), np.array([0.2, 0.1, -0.1, 0.05][:d])):
        for a in (0.1, 0.05, 0.025):
            pp = a * 1e-3 * e; pa = a * P
            R1 = max(np.max(np.abs(-2 * even(np.linalg.inv(D(pp)) @ V(mu, pp, pa) @ np.linalg.inv(D(pa)), g5))) for mu in range(d))
            cs[(P[0], a)] = a * R1 * (a * 1e-3)
    vals_ = list(cs.values())
    print(f"     physical units: R1_phys |p'_phys| = " + ", ".join(f"{v:.4e}" for v in vals_) + "  (P1: a = 0.1, 0.05, 0.025; P2: same)")
    check(all(abs(vals_[i] / vals_[i + 1] - 2) < 0.02 for i in (0, 1, 3, 4)) and abs(vals_[2] / vals_[5] - 1) < 0.2,
          f"Wilson {d}D: singular O(g) term R1 ~ c a/|p'| with c = O(1) and (nearly) independent of P: one power of a")

# BMHV mode: 2D bar (gamma_bar = s1 x 1, s2 x 1), g5 = s3 x 1, gamma_hat = s3 x s1 (commutes with g5, anticommutes with gamma_bar)
gb = [np.kron(s1, I2), np.kron(s2, I2)]; G5 = np.kron(s3, I2); gh = np.kron(s3, s1)
assert np.allclose(gh @ G5, G5 @ gh) and all(np.allclose(gh @ g + g @ gh, 0) for g in gb)
Dm = lambda p, k: sum(1j * gb[m] * p[m] for m in range(2)) + 1j * gh * k
Vb = lambda mu: 1j * gb[mu]
p = np.array([0.7, -0.4]); e = np.array([0.6, 0.8])
for mu_k in (1.0, 0.3, 0.1, 0.03, 0.0):
    if mu_k == 0.0:
        vals = [np.max(np.abs(-2 * even(np.linalg.inv(Dm(t * e, 0)) @ Vb(0) @ np.linalg.inv(Dm(p, 0)), G5))) for t in (0.1, 0.01)]
        print(f"   BMHV mode khat = 0 (4D external data): |R1| = {vals[0]:.1e}, {vals[1]:.1e}")
        check(max(vals) < 1e-14, "BMHV: R1 = 0 identically at khat = 0 (evanescent at O(g))")
        continue
    vals = [np.max(np.abs(-2 * even(np.linalg.inv(Dm(t * e, mu_k)) @ Vb(0) @ np.linalg.inv(Dm(p, mu_k)), G5))) for t in (1e-1, 1e-3, 1e-5)]
    grid = np.linspace(-3, 3, 241)
    mx = max(np.max(np.abs(-2 * even(np.linalg.inv(Dm(np.array([a, b]), mu_k)) @ Vb(0) @ np.linalg.inv(Dm(np.array([c, f]), mu_k)), G5)))
             for a, b, c, f in rng.uniform(-3 * mu_k, 3 * mu_k, (400, 4)))
    # exact per-mode formula at O(g): R_A = -2i khat gh (-Dbar^2+k^2)^{-1};  -Dbar_A^2 at O(g) = pbar'.V + V.pbar ...  check directly
    pp = 1e-3 * e
    Sp, S = np.linalg.inv(Dm(pp, mu_k)), np.linalg.inv(Dm(p, mu_k))
    R1 = -2 * even(Sp @ Vb(0) @ S, G5)
    D0p, D0 = Dm(pp, 0) , Dm(p, 0)            # Dbar(p) = i pbar-slash ;  O(g) part of Dbar_A: V
    H1 = -(D0p @ Vb(0) + Vb(0) @ D0)          # O(g) part of -Dbar_A^2
    R1_formula = -2j * mu_k * gh @ (-(np.eye(4) / (pp @ pp + mu_k ** 2)) @ H1 / (p @ p + mu_k ** 2))
    dev = np.max(np.abs(R1 - R1_formula))
    print(f"   BMHV mode mu = {mu_k}: |R1(t e,p)| at t = 1e-1,1e-3,1e-5: " + " ".join(f"{v:.4e}" for v in vals)
          + f";  max over |p|,|p'| < 3mu of |R1| = {mx:.3e} (mu^2 * max = {mx * mu_k ** 2:.3f}); exact formula dev {dev:.1e}")
    check(abs(vals[-1] / vals[-2] - 1) < 5e-3 and dev < 1e-12, f"BMHV mode mu = {mu_k}: R1 bounded as pbar' -> 0; equals O(g) of -2i khat-slash(-Dbar_A^2+khat^2)^-1")

print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
