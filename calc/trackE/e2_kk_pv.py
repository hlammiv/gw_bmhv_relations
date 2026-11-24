"""Track E, script 2: BMHV = Kaluza-Klein / Pauli-Villars tower at one loop; GW "R" for continuum regulators.

 (A) Pointwise (no integration): for integer d = 4+2 (and 2+2) the BMHV fermion loop with 4D (2D) external legs and the
     evanescent breaking insertion 2 gamma5 i phat-slash equals 2^k copies of a 4D (2D) loop of a Dirac fermion of
     mass mu = |phat| with the Pauli-Villars insertion 2 mu gamma5.
 (B) DR-measure lemma:  lim_{kappa->0} (1/Gamma(kappa)) int_0^inf dt t^(kappa-1) G(t) = G(0) - G(inf)
     ( = int d^{2 kappa}phat / pi^kappa  G(phat^2) ), checked on closed forms (sympy) and numerically (mpmath).
 (C) 2D: T_nu(q) = - int d^2p/(2pi)^2 tr[2 mu g5 S(p) i g_nu S(p+q)] = -(i/pi) eps_{nu lam} q_lam g(q^2/mu^2),
     g = int_0^1 dx mu^2/(mu^2 + x(1-x) q^2);  g = 1 - pi Q^2 Pi_mu(Q^2)  (vector vacuum polarization)
     => Schwinger-term sum rule lim Q^2 Pi = 1/pi for every mass, and = 0 for (fermion - PV ghost).
 (D) Direct BMHV integral in d = 2+2 kappa and d = 4+2 kappa versus the lemma.
 (E) 4D: PVV numerator is pointwise 8 i mu^2 eps k1 k2 (convention below) and int d^4p/(2pi)^4 (p^2+mu^2)^-3 = 1/(32 pi^2 mu^2):
     coefficient 1/(4 pi^2) per diagram, 1/(2 pi^2) for the two crossed diagrams, independent of mu.
 (F) GW form {g5, S} = g5 R:  Pauli-Villars D_PV = M D/(D+M) has R = 2/M (constant, local);
     Wilson has R_W = 2W/(s^2+W^2), non-analytic at p=0 (direction-dependent O(p^2) term);
     BMHV/KK has R = 2 mu tau /(pbar^2+mu^2): the same functional form as Wilson.
 (H) Full 2D vacuum polarization at fixed mu by SYMMETRIC integration; lemma gives the transverse DR result (G(inf) != 0).
 (I) R = g5{g5,S} depends on the packaging: PV ratio operator 2/M, PV ghost 2M/(p^2+M^2), physical field 0;
     2D overlap R = a exactly, Wilson R = a[1 - a^2 p1^2 p2^2/(2p^2) + ...].
 (J) Partial fractions of the higher-derivative propagator: weights (1,-1/2,-1/2).
 (B) also: non-rational test functions via the integration-by-parts form, and the 1/kappa pole for a log (failure mode).
 (G) Chirally symmetric gauge-covariant higher-derivative regulator D = i pslash (1+p^2/Lam^2)^N does not regulate
     one loop: the 2D surface term of the vacuum polarization is (2N+1)/(2 pi) instead of 0.
"""
import itertools
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
I2 = np.eye(2, dtype=complex)
rng = np.random.default_rng(3)

# ---------------------------------------------------------------- (A)
def cl4():
    g = [np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx), np.kron(sz, sy)]
    return g, g[0] @ g[1] @ g[2] @ g[3]

g4, g5 = cl4()
tau = [sx, sy]                                   # taste Clifford generators, k = 1
gbar = [np.kron(g, I2) for g in g4]; ghat = [np.kron(g5, t) for t in tau]; G5 = np.kron(g5, I2)
worst = 0.0
for _ in range(100):
    pb = rng.normal(size=4); ph = rng.normal(size=2); k1 = rng.normal(size=4); k2 = rng.normal(size=4); mu = np.linalg.norm(ph)
    sl4 = lambda v: sum(v[i] * g4[i] for i in range(4))
    sl6b = lambda v: sum(v[i] * gbar[i] for i in range(4))
    phs = ph[0] * ghat[0] + ph[1] * ghat[1]
    S6 = lambda v: np.linalg.inv(1j * (sl6b(v) + phs))
    Sm = lambda v: np.linalg.inv(1j * sl4(v) + mu * np.eye(4))
    for al, be in itertools.product(range(4), repeat=2):
        lhs = np.trace(2 * G5 @ (1j * phs) @ S6(pb) @ gbar[al] @ S6(pb + k1) @ gbar[be] @ S6(pb - k2))
        rhs = 2 * np.trace(2 * mu * g5 @ Sm(pb) @ g4[al] @ Sm(pb + k1) @ g4[be] @ Sm(pb - k2))
        worst = max(worst, abs(lhs - rhs))
assert worst < 1e-10, worst
print(f"(A) d=6 BMHV breaking-insertion triangle integrand == 2 x (4D PV integrand, mass |phat|): max dev {worst:.1e}")

# 2D base, k=1 (d=4 realised as 2+2)
g2 = [sx, sy]; g5_2 = sz
gb2 = [np.kron(g, I2) for g in g2]; gh2 = [np.kron(g5_2, t) for t in tau]; G5_2 = np.kron(g5_2, I2)
worst = 0.0
for _ in range(100):
    pb = rng.normal(size=2); ph = rng.normal(size=2); q = rng.normal(size=2); mu = np.linalg.norm(ph)
    sl2 = lambda v: v[0] * sx + v[1] * sy
    slb = lambda v: v[0] * gb2[0] + v[1] * gb2[1]
    phs = ph[0] * gh2[0] + ph[1] * gh2[1]
    Sd = lambda v: np.linalg.inv(1j * (slb(v) + phs)); Sm = lambda v: np.linalg.inv(1j * sl2(v) + mu * I2)
    for nu in range(2):
        lhs = np.trace(2 * G5_2 @ (1j * phs) @ Sd(pb) @ (1j * gb2[nu]) @ Sd(pb + q))
        rhs = 2 * np.trace(2 * mu * g5_2 @ Sm(pb) @ (1j * g2[nu]) @ Sm(pb + q))
        worst = max(worst, abs(lhs - rhs))
        # closed form of the 2D numerator
        eps = np.array([[0, 1], [-1, 0]])
        cf = 2 * mu * 2j * mu * (eps[nu] @ q) / ((pb @ pb + mu**2) * ((pb + q) @ (pb + q) + mu**2))
        worst = max(worst, abs(rhs / 2 - cf))
assert worst < 1e-10, worst
print(f"(A) d=2+2 BMHV breaking-insertion bubble integrand == 2 x (2D PV integrand) == closed form: max dev {worst:.1e}")

# ---------------------------------------------------------------- (B)
kap, m, t = sp.symbols('kappa m t', positive=True)
def mellin_over_gamma(a, b):
    """(1/Gamma(kappa)) int_0^inf dt t^(kappa-1) t^a m^(2(b-a)) /(t+m^2)^b  (analytically continued in kappa)."""
    return m**(2 * kap) * sp.gamma(kap + a) * sp.gamma(b - kap - a) / (sp.gamma(b) * sp.gamma(kap))
tests = [((0, 1), 1), ((0, 2), 1), ((0, 3), 1),      # G(0)=1, G(inf)=0
         ((1, 1), -1), ((2, 2), -1),                 # G(0)=0, G(inf)=1
         ((1, 2), 0), ((1, 3), 0), ((2, 3), 0)]      # G(0)=0, G(inf)=0
tests += [((2, 1), 1), ((3, 2), 2)]                  # power growth: G = t/m^2 - 1 + ..., t/m^2 - 2 + ...: I(0) = G(0) - (constant term at infinity)
for (a, b), expect in tests:
    val = sp.limit(mellin_over_gamma(a, b), kap, 0)
    assert sp.simplify(val - expect) == 0, ((a, b), val)
# numerical confirmation of the Beta-function formula inside its strip of convergence
for (a, b), kv in [((0, 2), 0.3), ((1, 3), 0.4), ((1, 2), -0.5), ((1, 1), -0.3)]:
    num = mp.quad(lambda x: x**(kv - 1) * x**a / (x + 1)**b, [0, 1, mp.inf]) / mp.gamma(kv)
    ana = mp.gamma(kv + a) * mp.gamma(b - kv - a) / (mp.gamma(b) * mp.gamma(kv))
    assert abs(num - ana) < 1e-4, (a, b, num, ana)   # endpoint-singular quadrature
# direct numerical check of the lemma (no continuation needed when G(0)=0): 2D anomaly function g(t), q^2 = 1
gfun = lambda tt: mp.quad(lambda x: tt / (tt + x * (1 - x)), [0, 1])
for kv in (-0.02, -0.005):
    # for kappa<0 the integral converges; the slowly decaying tail int_1^inf t^(kappa-1) g(inf) = -1/kappa is done exactly
    val = (mp.quad(lambda tt: tt**(kv - 1) * gfun(tt), [0, 1]) + mp.quad(lambda tt: tt**(kv - 1) * (gfun(tt) - 1), [1, mp.inf])
           - 1 / mp.mpf(kv)) / mp.gamma(kv)
    print(f"(B) kappa = {kv}: (1/Gamma) int t^(kappa-1) g(t) = {float(val):+.5f}   (lemma: g(0)-g(inf) = -1)")
    assert abs(val + 1) < 5 * abs(kv) + 1e-3
for name, dG, expect in [("exp(-t)", lambda x: -mp.exp(-x), 1), ("(2/pi)atan t", lambda x: (2 / mp.pi) / (1 + x**2), -1),
                         ("sqrt(t/(1+t))", lambda x: mp.mpf(1) / (2 * mp.sqrt(x) * (1 + x)**1.5), -1)]:
    for kv in (0.01, -0.01):
        val = -mp.quad(lambda x: x**kv * dG(x), [0, 1, mp.inf]) / mp.gamma(kv + 1)
        assert abs(val - expect) < 0.03, (name, kv, val)
# failure mode: a log at infinity gives a 1/kappa pole (4D vacuum polarization at fixed mu is log divergent: not covered)
assert abs(mp.quad(lambda x: x**-0.5 / (1 + x), [0, 1, mp.inf]) - (-mp.pi / mp.sin(-0.5 * mp.pi))) < 1e-8   # int t^kappa/(1+t) = -pi/sin(pi kappa)
pole = [-(-mp.pi / mp.sin(mp.pi * kv)) / mp.gamma(kv + 1) for kv in (-0.02, -0.005)]
assert abs(pole[0] * 0.02 + 1) < 0.05 and abs(pole[1] * 0.005 + 1) < 0.05      # ~ 1/kappa
print(f"(B) G = ln(1+t): continuation = {float(pole[0]):+.1f}, {float(pole[1]):+.1f} at kappa = -0.02, -0.005  (1/kappa pole: lemma does not apply)")
print("(B) DR-measure lemma  G(0) - G(inf)  verified on 10 closed forms (incl. power-growing G) and numerically")

# ---------------------------------------------------------------- (C)
def T2(mu, q):
    """-(1/(2pi)^2) int d^2p tr[2 mu g5 S(p) i g_nu S(p+q)] with explicit 2x2 matrices, nu = 0,1."""
    out = []
    for nu in range(2):
        def f(r, th):
            p = np.array([r * np.cos(th), r * np.sin(th)]) - q / 2
            S = lambda v: np.linalg.inv(1j * (v[0] * sx + v[1] * sy) + mu * I2)
            return (-np.trace(2 * mu * sz @ S(p) @ (1j * g2[nu]) @ S(p + q)) * r / (2 * np.pi)**2).imag
        val, err = integrate.dblquad(f, 0, 2 * np.pi, 0, np.inf, epsabs=1e-10, epsrel=1e-10)
        out.append(1j * val)
    return np.array(out)
eps = np.array([[0, 1], [-1, 0]])
for mu, q in [(1.0, np.array([0.3, 0.0])), (0.5, np.array([0.7, -1.1])), (3.0, np.array([0.2, 0.4]))]:
    num = T2(mu, q)
    gval = integrate.quad(lambda x: mu**2 / (mu**2 + x * (1 - x) * (q @ q)), 0, 1)[0]
    ana = -(1j / np.pi) * (eps @ q) * gval
    assert np.allclose(num, ana, atol=1e-7), (num, ana)
    # vacuum polarization identity g = 1 - pi Q^2 Pi(Q^2), Pi = (1/pi) int x(1-x)/(mu^2+x(1-x)Q^2)
    Pi = integrate.quad(lambda x: x * (1 - x) / (mu**2 + x * (1 - x) * (q @ q)), 0, 1)[0] / np.pi
    assert abs(gval - (1 - np.pi * (q @ q) * Pi)) < 1e-12
print("(C) 2D: T_nu = -(i/pi) eps_{nu lam} q_lam g(q^2/mu^2) verified by 2D quadrature; g = 1 - pi Q^2 Pi")
for Q2 in (1e2, 1e4, 1e6):
    Pi = integrate.quad(lambda x: x * (1 - x) / (1.0 + x * (1 - x) * Q2), 0, 1, limit=200)[0] / np.pi
    print(f"    Schwinger sum rule, m=1: pi Q^2 Pi(Q^2) at Q^2={Q2:.0e}: {np.pi*Q2*Pi:.5f}  (-> 1; minus PV ghost -> 0)")

# ---------------------------------------------------------------- (D)
kp, Delta = sp.symbols('kappa Delta', positive=True)
# d = 2+2kappa: int d^dl/pi^(d/2) lhat^2/(l^2+Delta)^2, lhat^2 -> (2kappa/d) l^2
d = 2 + 2 * kp
I2d = (2 * kp / d) * (d / 2) * sp.gamma(1 - d / 2) / sp.gamma(2) * Delta**(d / 2 - 1)
assert sp.limit(I2d, kp, 0) == -1
# d = 4+2kappa: int d^dl/pi^(d/2) lhat^2/(l^2+Delta)^3
d = 4 + 2 * kp
I4d = (2 * kp / d) * (d / 2) * sp.gamma(2 - d / 2) / sp.gamma(3) * Delta**(d / 2 - 2)
assert sp.limit(I4d, kp, 0) == -sp.Rational(1, 2)
# lemma side: G2(mu^2) = int d^2l/pi mu^2/(l^2+mu^2+Delta)^2 = mu^2/(mu^2+Delta) ; G4 = mu^2/(2(mu^2+Delta))
for dv, npow, lim in [(1.4, 2, None), (3.3, 3, None)]:
    Dl = 0.7
    num = integrate.quad(lambda l: 2 * l**(dv - 1) / float(mp.gamma(dv / 2)) * l**2 / (l**2 + Dl)**npow, 0, np.inf)[0]   # int d^dl/pi^(d/2) l^2/(l^2+Delta)^n
    ana = (dv / 2) * float(mp.gamma(npow - 1 - dv / 2)) / float(mp.gamma(npow)) * Dl**(dv / 2 + 1 - npow)
    assert abs(num - ana) < 1e-6 * abs(ana), (dv, num, ana)
print("(D) direct BMHV integrals: d->2: -1 = -G(inf);  d->4: -1/2 = -G(inf)   (sympy limits; the d-dim master formula checked by radial quadrature at d=1.4, 3.3)")

# ---------------------------------------------------------------- (E)
lev = np.zeros((4, 4, 4, 4))
for perm in itertools.permutations(range(4)):
    lev[perm] = np.linalg.det(np.eye(4)[list(perm)])
worst = 0.0; sgn_samples = []
for _ in range(30):
    p = rng.normal(size=4); k1 = rng.normal(size=4); k2 = rng.normal(size=4); mu = abs(rng.normal()) + 0.3
    sl4 = lambda v: sum(v[i] * g4[i] for i in range(4))
    Sm = lambda v: np.linalg.inv(1j * sl4(v) + mu * np.eye(4))
    den = (p @ p + mu**2) * ((p + k1) @ (p + k1) + mu**2) * ((p - k2) @ (p - k2) + mu**2)
    for al, be in itertools.product(range(4), repeat=2):
        num = np.trace(2 * mu * g5 @ Sm(p) @ g4[al] @ Sm(p + k1) @ g4[be] @ Sm(p - k2)) * den
        cf = 8 * mu**2 * np.einsum('rs,r,s->', lev[al, be], k1, k2)
        sgn_samples.append((num, cf))
        worst = max(worst, abs(abs(num) - abs(cf)))
assert worst < 1e-8, worst
big = [(n_, c_) for n_, c_ in sgn_samples if abs(c_) > 1e-3]
ratios = np.array([n_ / c_ for n_, c_ in big])
assert np.allclose(ratios, ratios[0], atol=1e-8) and abs(abs(ratios[0]) - 1) < 1e-8      # one fixed phase for all momenta/indices
print(f"(E) phase of the 4D numerator relative to 8 mu^2 eps^(ab rs) k1_r k2_s: {ratios[0]:.6f} (constant)")
rad = integrate.quad(lambda r: 2 * np.pi**2 * r**3 / (r**2 + 1.7**2)**3, 0, np.inf)[0] / (2 * np.pi)**4
assert abs(rad - 1 / (32 * np.pi**2 * 1.7**2)) < 1e-12
print("(E) 4D: |tr[2mu g5 S g^a S g^b S]| * denominators = 8 mu^2 |eps^{ab rs} k1_r k2_s| pointwise; "
      "coefficient 8 mu^2/(32 pi^2 mu^2) = 1/(4 pi^2) per diagram")

# ---------------------------------------------------------------- (F)
M = 2.3
for _ in range(20):
    p = rng.normal(size=4); D = 1j * sum(p[i] * g4[i] for i in range(4))
    Dpv = M * D @ np.linalg.inv(D + M * np.eye(4)); Spv = np.linalg.inv(Dpv)
    assert np.allclose(g5 @ Spv + Spv @ g5, 2 * g5 / M)
    assert np.allclose(g5 @ Dpv + Dpv @ g5, (2 / M) * Dpv @ g5 @ Dpv)
p_, c1, c2 = sp.symbols('p c1 c2', real=True)
def RW(n1, n2):
    p1, p2 = p_ * n1, p_ * n2
    W = (1 - sp.cos(p1)) + (1 - sp.cos(p2)); s2 = sp.sin(p1)**2 + sp.sin(p2)**2
    return sp.series(2 * W / (s2 + W**2), p_, 0, 4).removeO()
ser_axis = RW(1, 0); ser_diag = RW(1 / sp.sqrt(2), 1 / sp.sqrt(2))
assert sp.simplify(ser_axis - 1) == 0 and sp.simplify(ser_diag - (1 - p_**2 / 8)) == 0
print(f"(F) PV: {{g5,S}} = 2 g5/M exactly.  Wilson (2D, r=a=1): R_W = {ser_axis} along an axis, {ser_diag} along the diagonal"
      " -> non-analytic at p=0, i.e. non-local R")

# ---------------------------------------------------------------- (G)
for N in (0, 1, 2):
    P = 50.0; Lam = 1.0
    def integrand(th, lam, nu):
        p = P * np.array([np.cos(th), np.sin(th)]); h = 1e-4
        lnv2 = lambda v: np.log((v @ v) * (1 + (v @ v) / Lam**2)**(2 * N))
        e = np.eye(2)[nu]
        dln = (lnv2(p + h * e) - lnv2(p - h * e)) / (2 * h)
        return P * (p[lam] / P) * dln / (2 * np.pi)**2
    s00 = integrate.quad(integrand, 0, 2 * np.pi, args=(0, 0))[0]; s01 = integrate.quad(integrand, 0, 2 * np.pi, args=(0, 1))[0]
    assert abs(s00 - (2 * N + 1) / (2 * np.pi)) < 2e-3 and abs(s01) < 1e-6
    print(f"(G) higher-derivative N={N}: surface term of Pi_00(0) = {s00:.5f} = (2N+1)/(2 pi) = {(2*N+1)/(2*np.pi):.5f}")
# ---------------------------------------------------------------- (H) full 2D vacuum polarization (gamma5-even amplitude)
# Pi_{nu lam}^{(mu)}(q) = - int d^2p/(2pi)^2 tr[i g_nu S(p) i g_lam S(p+q)], inner integral conditionally convergent:
# SYMMETRIC integration (disc centred at -q/2).  Claim: = (1/2pi)[delta + 2 (q q - q^2 delta) J], J = int x(1-x)/(mu^2+x(1-x)q^2).
def Pi2(mu, q, P=400.0, nr=4000, nth=256):
    r = (np.arange(nr) + 0.5) * P / nr; th = (np.arange(nth) + 0.5) * 2 * np.pi / nth
    R_, TH = np.meshgrid(r, th, indexing='ij')
    p = np.stack([R_ * np.cos(TH) - q[0] / 2, R_ * np.sin(TH) - q[1] / 2]); k = p + q[:, None, None]
    dp = (p**2).sum(0) + mu**2; dk = (k**2).sum(0) + mu**2
    out = np.zeros((2, 2))
    for nu in range(2):
        for lam in range(2):
            # tr[g_nu (-i pslash+mu) g_lam (-i kslash+mu)] = -2(p_nu k_lam + p_lam k_nu - delta p.k) + 2 mu^2 delta
            trc = -2 * (p[nu] * k[lam] + p[lam] * k[nu] - (nu == lam) * (p * k).sum(0)) + 2 * mu**2 * (nu == lam)
            out[nu, lam] = np.sum(trc / (dp * dk) * R_) * (P / nr) * (2 * np.pi / nth) / (2 * np.pi)**2
    return out
mu, q = 0.8, np.array([0.6, -0.9])
J = integrate.quad(lambda x: x * (1 - x) / (mu**2 + x * (1 - x) * (q @ q)), 0, 1)[0]
ana = (np.eye(2) + 2 * (np.outer(q, q) - (q @ q) * np.eye(2)) * J) / (2 * np.pi)
num = Pi2(mu, q)
assert np.allclose(num, ana, atol=2e-4), (num, ana)
# lemma: G(0) - G(inf) with G(inf) = delta/(2pi) (non-decoupling surface term) equals the transverse DR result -(1/pi)(delta - qq/q^2)
G0 = (np.eye(2) + 2 * (np.outer(q, q) - (q @ q) * np.eye(2)) / (q @ q)) / (2 * np.pi); Ginf = np.eye(2) / (2 * np.pi)
assert np.allclose(G0 - Ginf, -(np.eye(2) - np.outer(q, q) / (q @ q)) / np.pi)
print("(H) full 2D vacuum polarization: fixed-mu amplitude (symmetric integration) verified; G(0)-G(inf) = -(1/pi)(delta - qq/q^2), transverse")

# ---------------------------------------------------------------- (I) R depends on the packaging
M = 2.3; p = rng.normal(size=4); psl = sum(p[i] * g4[i] for i in range(4)); D = 1j * psl; one4 = np.eye(4)
Rof = lambda Sx: g5 @ (g5 @ Sx + Sx @ g5)
R_ratio = Rof(np.linalg.inv(M * D @ np.linalg.inv(D + M * one4)))
R_ghost = Rof(np.linalg.inv(D + M * one4)); R_phys = Rof(np.linalg.inv(D))
assert np.allclose(R_ratio, 2 / M * one4) and np.allclose(R_ghost, 2 * M / (p @ p + M**2) * one4) and np.allclose(R_phys, 0)
# BMHV: one phat-mode (mass m, after the chiral rotation) has full-operator R = 2m/(pbar^2+m^2); its ratio operator has R = 2/m
# 2D lattice, a = 1: Wilson R versus overlap R
def lat(p1, p2):
    s = np.sin(p1) * sx + np.sin(p2) * sy; W = (1 - np.cos(p1)) + (1 - np.cos(p2))
    Dw0 = 1j * s + W * I2; Dw1 = Dw0 - I2
    Dov = I2 + Dw1 @ np.linalg.inv(np.linalg.cholesky(Dw1.conj().T @ Dw1).conj().T)   # 1 + Dw (Dw^+ Dw)^(-1/2): Dw normal here
    w, v = np.linalg.eigh(Dw1.conj().T @ Dw1); Dov = I2 + Dw1 @ (v @ np.diag(w**-0.5) @ v.conj().T)
    r = lambda Dx: (sz @ (sz @ np.linalg.inv(Dx) + np.linalg.inv(Dx) @ sz))
    return r(Dw0), r(Dov)
for pp in [(0.3, 0.2), (1.2, -0.7), (0.05, 0.08)]:
    Rw, Ro = lat(*pp)
    assert np.allclose(Ro, I2, atol=1e-10) and abs(Rw[0, 0] - 1) > 1e-6
th = sp.symbols('theta', real=True)
p1s, p2s = p_ * sp.cos(th), p_ * sp.sin(th)
Ws = (1 - sp.cos(p1s)) + (1 - sp.cos(p2s)); s2s = sp.sin(p1s)**2 + sp.sin(p2s)**2
ser = sp.series(2 * Ws / (s2s + Ws**2), p_, 0, 4).removeO()
diff_ = sp.lambdify(th, (ser - (1 - p_**2 * sp.cos(th)**2 * sp.sin(th)**2 / 2)).subs(p_, 0.37))
assert all(abs(diff_(t_)) < 1e-12 for t_ in (0.1, 0.7, 1.9, 2.8)), ser
print("(I) PV: R = 2/M (ratio operator), 2M/(p^2+M^2) (ghost field), 0 (physical field).  Overlap R = a exactly; "
      "Wilson R = a[1 - a^2 p1^2 p2^2/(2 p^2) + ...]")

# ---------------------------------------------------------------- (J) higher-derivative operator as 'species' by partial fractions
x, Lm = sp.symbols('x Lambda', positive=True)      # x stands for i pslash (commuting symbol), N = 1: 1/(x (1 - x^2/Lam^2))
pf = sp.apart(1 / (x * (1 - x**2 / Lm**2)), x)
assert sp.simplify(pf - (1 / x - sp.Rational(1, 2) * (1 / (x + Lm) + 1 / (x - Lm)))) == 0
print("(J) 1/(i pslash (1+p^2/Lam^2)) = 1/(i pslash) - (1/2)[1/(i pslash+Lam) + 1/(i pslash-Lam)]: weights (1,-1/2,-1/2) sum to zero,"
      " yet (G) shows the loop is unregulated")
print("e2: all assertions passed")
