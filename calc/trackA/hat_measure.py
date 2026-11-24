"""Evanescent-measure lemma and independent (non-Feynman-parameter) checks.  Run: python3 hat_measure.py

Lemma (sharp form of Conjecture A for one-loop, purely-2D external data):
   lim_{n->0} int d^n khat/(2pi)^n g(khat^2) = g(0) - g(infinity),      n = d-2 = -2 eps,
for g continuous at 0 and g(t) = g_inf + O(t^{-delta}) at infinity (analytic continuation in n).
So a d-dim BMHV integral = (2D integral at khat=0) - (2D integral at |khat| = infinity):
|khat| acts as a Pauli-Villars-like mass and only the infinite-mass (local) limit survives.

Checks:
 (A) the lemma, by exact Mellin continuation (sympy) and numerically (mpmath);
 (B) anomaly integral int khat^2/(k^2 (k+q)^2) = -1/(4pi) from g(0)-g(inf) with 2D integrals;
 (C) the L-R mixing term of standard BMHV, + (e^2/2pi) c+ c- delta, same way;
 (D) the literal field-independent-R0 shift, -(e^2/6pi) c+ c- delta, by direct numerical
     2D integration at q=0, |khat|=1 (completely independent of bmhv2d.loop).
"""
import sympy as sp, mpmath as mp, numpy as np
from scipy import integrate
from bmhv2d import *

ok = True
def report(name, val, target, tol=1e-6):
    global ok
    good = abs(val - target) < tol
    ok &= good
    print(f"  [{'OK' if good else 'FAIL'}] {name}: {val:.10f}  vs  {target:.10f}")

# ---------------- (A) lemma
print("(A) lemma  int d^n khat/(2pi)^n g = g(0) - g(inf)  as n -> 0")
mp.mp.dps = 30
def hatint(gfun, nn, sing0=True):
    """pi^{n/2}/((2pi)^n Gamma(n/2)) int_0^inf dt t^{n/2-1} gfun(t), by quadrature (must converge at this n)."""
    s = nn / 2
    if sing0:   # integrable endpoint singularity t^{s-1}, s>0 small: treat g(0)/s exactly
        I = gfun(0) / s + mp.quad(lambda tt: tt**(s - 1) * (gfun(tt) - gfun(0)), [0, mp.mpf('1e-6'), mp.mpf('1e-3'), 1]) \
            + mp.quad(lambda tt: tt**(s - 1) * gfun(tt), [1, 100, mp.inf])
    else:       # s<0 small, gfun(t) ~ t at 0 and -> const at infinity: tail const * t^{s-1} treated exactly
        ginf_ = gfun(mp.mpf('1e40'))
        I = mp.quad(lambda tt: tt**(s - 1) * gfun(tt), [0, 1]) - ginf_ / s \
            + mp.quad(lambda tt: tt**(s - 1) * (gfun(tt) - ginf_), [1, 100, mp.inf])
    return mp.pi**s / mp.gamma(s) / (2 * mp.pi)**nn * I
# g = mu2/(t+mu2): converges for 0 < n/2 < 1; g(0)-g(inf) = 1
for nn in (mp.mpf('1e-3'), mp.mpf('1e-5')):
    report(f"g = 3/(t+3), quadrature in the strip, n={float(nn):.0e}", float(hatint(lambda tt: 3 / (tt + 3), nn)), 1.0, tol=30 * float(nn))
# g = t/(t+mu2): converges for -1 < n/2 < 0; g(0)-g(inf) = -1.  (Evaluated on the other side of n=0.)
for nn in (mp.mpf('-1e-3'), mp.mpf('-1e-5')):
    report(f"g = t/(t+3), quadrature in the strip, n={float(nn):.0e}", float(hatint(lambda tt: tt / (tt + 3), nn, sing0=False)), -1.0, tol=30 * abs(float(nn)))
# referee's non-smooth example g = (2+sqrt t)/(1+sqrt t): g(0)-g(inf) = 1, via the split used in the proof
for nn in (mp.mpf('1e-3'), mp.mpf('1e-5')):
    hh = lambda tt: (2 + mp.sqrt(tt)) / (1 + mp.sqrt(tt)) - tt / (tt + 1)
    val = hatint(hh, nn) + mp.pi**(nn / 2) / mp.gamma(nn / 2) / (2 * mp.pi)**nn * mp.gamma(1 + nn / 2) * mp.gamma(-nn / 2)
    report(f"g = (2+sqrt t)/(1+sqrt t), n={float(nn):.0e}", float(val), 1.0, tol=300 * float(nn))
# failure mode 1: g ~ log t at infinity gives a pole, not g(0)-g(inf)
print("  note: for g = log(1+t) (UV-divergent sub-integral) the hat integral is -Gamma(-n/2) x prefactor ~ 2/n: a pole. Lemma not applicable.")

g = lambda tt: (3 * tt**2 + 2 * tt + 5) / (tt**2 + tt + 4) + 2 * mp.exp(-tt) * mp.cos(tt)   # g(0)=5/4+2, g(inf)=3
ginf = 3
for nn in (mp.mpf('1e-3'), mp.mpf('1e-5')):
    # subtract g_inf * t/(t+1) (done exactly above), integrate the rest numerically (converges for 0<n/2<1)
    h = lambda tt: g(tt) - ginf * tt / (tt + 1)
    # the t^{n/2-1} endpoint singularity is integrated exactly: int_0^1 t^{s-1} h = h(0)/s + int_0^1 t^{s-1}(h-h(0))
    rest = (h(0) / (nn / 2) + mp.quad(lambda tt: tt**(nn / 2 - 1) * (h(tt) - h(0)), [0, 1])
            + mp.quad(lambda tt: tt**(nn / 2 - 1) * h(tt), [1, 10, mp.inf]))
    val = mp.pi**(nn / 2) / mp.gamma(nn / 2) / (2 * mp.pi)**nn * (rest + ginf * mp.gamma(1 + nn / 2) * mp.gamma(-nn / 2))
    report(f"numeric, n={float(nn):.0e}", float(val), float(g(0) - ginf), tol=20 * float(nn))

# ---------------- helpers: 2D integral at fixed |khat| = m, q
def int2d(f, lim=np.inf):
    """int d^2k/(2pi)^2 f(k1,k2) in polar coordinates."""
    inner = lambda r: integrate.quad(lambda th: f(r * np.cos(th), r * np.sin(th)), 0, 2 * np.pi, epsabs=1e-12, epsrel=1e-12)[0]
    val = integrate.quad(lambda r: r * inner(r), 0, lim, epsabs=1e-11, epsrel=1e-11, limit=400)[0]
    return val / (2 * np.pi)**2

# ---------------- (B) anomaly integral
print("(B) anomaly integral via 2D integrals at fixed |khat| = m")
qq = (0.7, -0.4)
def gB(m):
    f = lambda a, b: m**2 / ((a * a + b * b + m * m) * ((a + qq[0])**2 + (b + qq[1])**2 + m * m))
    return int2d(f)
report("g(m=1e-3) -> g(0) = 0", gB(1e-3), 0.0, 1e-4)
report("g(m=1e3)  -> g(inf) = 1/(4pi)", gB(1e3), 1 / (4 * np.pi), 1e-6)
for mq0 in (1e-3, 1.0, 1e3):
    report(f"EXCEPTIONAL q = 0: g(m={mq0:g}) = 1/(4pi) for every m (so g(0+) = g(inf), DR value 0, not -1/(4pi))",
           int2d(lambda a, b: mq0**2 / (a * a + b * b + mq0**2)**2), 1 / (4 * np.pi), 1e-7)
print("   => DR value g(0)-g(inf) = -1/(4pi), as found by bmhv2d.loop(kh**2,1,1)")

# ---------------- (C) L-R mixing term of standard BMHV
print("(C) L-R mixing term of the standard BMHV vacuum polarisation")
S0n = lambda M: -sp.I * M
D2 = lambda a, b: (k1 + a)**2 + (k2 + b)**2 + kh**2
for (m_, n_) in ((1, 1), (2, 2), (1, 2)):
    num = tr(mul(G[m_] * Pp, S0n(K), G[n_] * Pm, S0n(KQ))) + tr(mul(G[m_] * Pm, S0n(K), G[n_] * Pp, S0n(KQ)))
    integrand = sp.simplify(num / (D2(0, 0) * D2(q1, q2)))
    f = sp.lambdify((k1, k2), integrand.subs({q1: 0, q2: 0, kh: 1}), 'numpy')
    ginf_ = int2d(lambda a, b: np.real(f(a, b)) + 0 * a)
    # Pi_LR = -e^2 * (g(0) - g(inf)) = e^2 g(inf)
    report(f"Pi_LR[{m_}{n_}]/e^2 = g(inf)", ginf_, (1 / (2 * np.pi)) * (m_ == n_), 1e-7)

# ---------------- (D) literal field-independent R0: shift of Pi
print("(D) literal-R0 shift of Pi (projected minus unprojected), 2D integral at q=0, |khat|=1")
def integrand_literal(vert, m_, n_, project):
    proj = odd if project else (lambda M: M)
    Vm, Vn = vert(m_), vert(n_)
    T = tr(mul(sp.I * K, proj(mul(S0n(K), Vm, S0n(KQ), Vn, S0n(K)))))
    U = tr(mul(sp.I * K, proj(mul(S0n(K), Vm, S0n(KQ))), sp.I * KQ, proj(mul(S0n(KQ), Vn, S0n(K)))))
    return 2 * T / (D2(0, 0)**2 * D2(q1, q2)) - U / (D2(0, 0)**2 * D2(q1, q2)**2)
for name, vert, target in (("vector", lambda m: G[m], -1 / (6 * np.pi)),
                           ("chiral", lambda m: G[m] * Pp, 0.0),
                           ("axial", lambda m: G[m] * g5, +1 / (6 * np.pi))):
    for (m_, n_) in ((1, 1), (2, 2)):
        diff = integrand_literal(vert, m_, n_, True) - integrand_literal(vert, m_, n_, False)
        f = sp.lambdify((k1, k2), sp.simplify(diff.subs({q1: 0, q2: 0, kh: 1})), 'numpy')
        ginf_ = int2d(lambda a, b: np.real(f(a, b)) + 0 * a)
        # (Pi' - Pi)/e^2 = -(M' - M) = -(g(0) - g(inf)) = g(inf)
        report(f"{name} [{m_}{n_}]: (Pi'-Pi)/e^2 = g(inf)", ginf_, target, 1e-7)

# ---------------- (C'),(D') the limits m -> 0+ and m -> infinity at NON-exceptional q (two-centre polar grids)
print("(C',D') limits at q = (0.7,-0.4): g(m -> 0+) = 0 and g(m -> inf) = target  (tests the limit, not the kh=0 substitution)")
sxn = np.array([[0, 1], [1, 0]], complex); syn = np.array([[0, -1j], [1j, 0]]); szn = np.diag([1, -1]).astype(complex)
G1n, G2n, GHn, G5n = np.kron(sxn, np.eye(2)), np.kron(syn, np.eye(2)), np.kron(szn, sxn), np.kron(szn, np.eye(2))
PPn, PMn = (np.eye(4) + G5n) / 2, (np.eye(4) - G5n) / 2
def polar(center, scale, nr=900, nth=96):
    tt, w = np.polynomial.legendre.leggauss(nr); tt = (tt + 1) / 2; w = w / 2
    rr = scale * tt**2 / (1 - tt); jac = scale * (2 * tt * (1 - tt) + tt**2) / (1 - tt)**2      # dense near r = 0
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    Rg, Tg = np.meshgrid(rr, th, indexing='ij')
    W = ((w * jac * rr)[:, None] * (2 * np.pi / nth) * np.ones_like(Tg)).ravel() / (2 * np.pi)**2
    return center[0] + (Rg * np.cos(Tg)).ravel(), center[1] + (Rg * np.sin(Tg)).ravel(), W
def int2c(F, qn, m):
    """int d^2k/(2pi)^2 F(k1,k2) with a partition of unity resolving the scale m at k = 0 and at k = -q."""
    tot = 0
    for c, other in (((0., 0.), (-qn[0], -qn[1])), ((-qn[0], -qn[1]), (0., 0.))):
        a, b, W = polar(c, max(m, 0.3))
        d_this = (a - c[0])**2 + (b - c[1])**2; d_oth = (a - other[0])**2 + (b - other[1])**2
        tot = tot + np.sum((W * d_oth / (d_this + d_oth)) * F(a, b), axis=-1)
    return tot
slb = lambda a, b: a[:, None, None] * G1n[None] + b[:, None, None] * G2n[None]
Sn = lambda a, b, m: -1j * (slb(a, b) + m * GHn[None]) / (a * a + b * b + m * m)[:, None, None]
Dn = lambda a, b, m: 1j * (slb(a, b) + m * GHn[None])
oddn = lambda Mx: (Mx - G5n[None] @ Mx @ G5n[None]) / 2
trn_ = lambda Mx: np.trace(Mx, axis1=1, axis2=2) / 2
def lit_diff(qn, m, Vi, Vj):
    def F(a, b):
        aq, bq = a + qn[0], b + qn[1]
        S0_, SQ_, D0_, DQ_ = Sn(a, b, m), Sn(aq, bq, m), Dn(a, b, m), Dn(aq, bq, m)
        out = 0
        for sign, pr in ((1, oddn), (-1, lambda Mx: Mx)):
            T = trn_(D0_ @ pr(S0_ @ Vi[None] @ SQ_ @ Vj[None] @ S0_)); Uu = trn_(D0_ @ pr(S0_ @ Vi[None] @ SQ_) @ DQ_ @ pr(SQ_ @ Vj[None] @ S0_))
            out = out + sign * (2 * T - Uu)
        return out
    return int2c(F, qn, m)
qn = (0.7, -0.4)
# L-R term
def LR(qn, m, i, j):
    V = [G1n, G2n]
    F = lambda a, b: trn_(V[i][None] @ PPn[None] @ Sn(a, b, m) @ V[j][None] @ PMn[None] @ Sn(a + qn[0], b + qn[1], m)) \
                     + trn_(V[i][None] @ PMn[None] @ Sn(a, b, m) @ V[j][None] @ PPn[None] @ Sn(a + qn[0], b + qn[1], m))
    return int2c(F, qn, m)
for i in range(2):
    report(f"L-R term [{i+1}{i+1}]: g(m=1e-3) -> 0", float(np.real(LR(qn, 1e-3, i, i))), 0.0, 1e-4)
    report(f"L-R term [{i+1}{i+1}]: g(m=1e3) -> 1/(2pi)", float(np.real(LR(qn, 1e3, i, i))), 1 / (2 * np.pi), 1e-5)
for name, verts, target in (("vector", [G1n, G2n], -1 / (6 * np.pi)), ("chiral", [G1n @ PPn, G2n @ PPn], 0.0), ("axial", [G1n @ G5n, G2n @ G5n], 1 / (6 * np.pi))):
    for (i, j) in ((0, 0), (1, 1), (0, 1)):
        sym = lambda m: 0.5 * (lit_diff(qn, m, verts[i], verts[j]) + lit_diff((-qn[0], -qn[1]), m, verts[j], verts[i]))
        g_small, g_mid, g_large = sym(0.003), sym(0.03), sym(300.0)
        report(f"literal-R0 {name} [{i+1}{j+1}]: g(m=0.003) -> 0  (g(0.03) = {np.real(g_mid):+.5f})", float(abs(g_small)), 0.0, 3e-4)
        report(f"literal-R0 {name} [{i+1}{j+1}]: g(m=300) -> target", float(np.real(g_large)), target * (i == j), 1e-5)

# ---------------- (E) constant field strength: Landau levels, g(m^2) = 2 tr[g5 m^2/(m^2 - Dslash^2)](x,x)
print("(E) constant F12 = B > 0 (e=1): g(m^2)/(B/pi) = sum_n [m^2/(m^2+(2n+2)B) - m^2/(m^2+2nB)]  (= -1 for all m>0)")
for m2 in (0.01, 1.0, 100.0):
    B = 0.8; Nmax = 200000; nn_ = np.arange(Nmax + 1)
    part = np.sum(m2 / (m2 + (2 * nn_ + 2) * B) - m2 / (m2 + 2 * nn_ * B))
    # direct partial sum; the neglected tail is bounded by m^2/(2 Nmax B)
    report(f"m^2 = {m2}: partial sum (N = {Nmax}) vs -1, tolerance = tail bound", float(part), -1.0, 1.01 * m2 / (2 * Nmax * B) + 1e-12)
print("   => g(inf) = -(e/pi) F12 (anomaly);  g(0+) = g(inf) here because of the zero modes (index density):")
print("      the perturbative statement g(0) = 0 assumes no zero modes.")

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
