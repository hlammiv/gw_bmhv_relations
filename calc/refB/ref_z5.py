"""Referee recomputation (independent of calc/trackB): one-loop finite axial renormalization in BMHV, massless QED.

Euclidean, S = psibar gamma.(d + ieA) psi + F^2/4, weight e^{-S}; S(l) = -i lslash/l^2; QED vertex -ie gamma^mu;
Feynman gauge photon delta_{mu nu}/k^2 (d-dimensional).  g5 = g1g2g3g4.  External momenta 4-dimensional, off shell.
An operator insertion psibar M psi enters amputated functions as +M.

Route A (operator insertion).  Ohat = 2 psibar g5 ghat.(d + ieA) psi:  vertices 2i g5 lhat-slash and 2ie g5 ghat^a.
   tree vertex of d_mu(psibar gbar_mu g5 psi), psi(p) e^{ipx}, psibar(p') e^{-ip'x}, q = p'-p:  i g5 qbar-slash.
   The gamma algebra is NOT assembled by hand: for integer n = 2,4,6,8 the numerators are built from explicit matrices,
   the loop-momentum average l^a l^b -> delta^{ab} l^2/d is done by summing over all d unit vectors, and the
   resulting coefficients are fitted as polynomials in n (3 points) and checked on the 4th, then continued to n=-2eps.
Route B (Larin's definition, hep-ph/9302240 eq. (recep)):  Z5 * Lambda_A = Lambda_V g5.
   Lambda_A^mu - Lambda_V^mu g5 at one loop from the same machinery.
Route C: fixed-|khat| ('tower') evaluation of diagram A with honest 4D integrals + the hat-measure,
   to see how much of Z5-1 the massive-mode / Pauli-Villars picture reproduces.
"""
import numpy as np
import sympy as sp

rng = np.random.default_rng(99)
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1.0])


def euclid(dim):
    m = dim // 2; out = []
    for k in range(m):
        for s in (sy, sx):
            mats = [np.eye(2)] * (m - k - 1) + [s] + [sz] * k
            g = mats[0]
            for o in mats[1:]:
                g = np.kron(g, o)
            out.append(g)
    return out


def coeff(M, basis):
    """M = c*basis ?  return c and relative residual."""
    c = np.vdot(basis, M) / np.vdot(basis, basis)
    return c, np.abs(M - c * basis).max() / max(np.abs(M).max(), 1e-300)


data = {}
for n in (2, 4, 6, 8):
    g = euclid(4 + n); d = 4 + n; g5 = g[0] @ g[1] @ g[2] @ g[3]; one = np.eye(len(g5))
    assert np.allclose(g5 @ g5, one)
    sl = lambda v: sum(v[i] * g[i] for i in range(len(v)))
    hat = lambda v: sum(v[i] * g[i] for i in range(4, d))
    unit = np.eye(d)
    p = np.r_[rng.normal(size=4), np.zeros(n)]; pp = np.r_[rng.normal(size=4), np.zeros(n)]; q = pp - p
    x, y = 0.23, 0.41                                # Feynman parameters (generic values)
    # ---- diagram A: gamma^mu S(l+P') [2i g5 lhat] S(l+P) gamma_mu, l = k + x p + y p'  (4-dim shift, lhat = khat)
    P, Pp = p - x * p - y * pp, pp - x * p - y * pp
    NA = lambda l: sum(g[m] @ sl(l + Pp) @ g5 @ hat(l) @ sl(l + P) @ g[m] for m in range(d))
    quadA = sum((NA(u) + NA(-u)) / 2 - NA(0 * u) for u in unit)       # sum_alpha Q_{alpha alpha}
    cA, rA = coeff(quadA, g5 @ sl(q))
    assert rA < 1e-12 and np.abs(NA(np.zeros(d))).max() < 1e-12       # only the l^2 term survives; it is prop. to g5 q
    # ---- diagrams B, C: l-independent parts (terms linear in l are odd)
    NB = sum(g5 @ g[a] @ sl(p) @ g[a] for a in range(4, d)); cB, rB = coeff(NB, g5 @ sl(p))
    NC = sum(g[a] @ sl(pp) @ g5 @ g[a] for a in range(4, d)); cC, rC = coeff(NC, g5 @ sl(pp))
    assert max(rB, rC) < 1e-12
    # ---- route B: axial vertex minus (vector vertex) g5, UV-divergent l^2 structure, for each barred mu
    cD = []
    for mu in range(4):
        NAx = lambda l: sum(g[m] @ sl(l) @ g[mu] @ g5 @ sl(l) @ g[m] for m in range(d))
        NV = lambda l: sum(g[m] @ sl(l) @ g[mu] @ sl(l) @ g[m] for m in range(d)) @ g5
        diff = sum(NAx(u) - NV(u) for u in unit)
        c, r = coeff(diff, g[mu] @ g5); assert r < 1e-12; cD.append(c)
        cv, rv = coeff(sum(NV(u) for u in unit), g[mu] @ g5); assert rv < 1e-12
    assert np.allclose(cD, cD[0])
    # the l-independent (UV-convergent) part of the difference must carry an explicit evanescent factor:
    NAx0 = sum(g[m] @ sl(Pp) @ g[0] @ g5 @ sl(P) @ g[m] for m in range(d)); NV0 = sum(g[m] @ sl(Pp) @ g[0] @ sl(P) @ g[m] for m in range(d)) @ g5
    bar_only = sum(g[m] @ sl(Pp) @ g[0] @ g5 @ sl(P) @ g[m] for m in range(4)) - sum(g[m] @ sl(Pp) @ g[0] @ sl(P) @ g[m] for m in range(4)) @ g5
    assert np.abs(bar_only).max() < 1e-12          # difference comes only from hatted photon polarisations, i.e. is O(n)
    data[n] = [np.real_if_close(v) for v in (cA, cB, cC, cD[0], cv)]
    print(f"n={n}: cA={cA.real:+.4f} cB={cB.real:+.4f} cC={cC.real:+.4f} cD={cD[0].real:+.4f} (vector: {cv.real:+.4f})")

nsym, eps, e = sp.symbols('n epsilon e')
polys = []
for j in range(5):
    pts = [(nn, sp.nsimplify(round(float(np.real(data[nn][j])), 9))) for nn in (2, 4, 6)]
    poly = sp.factor(sp.interpolate(pts, nsym))
    assert abs(float(poly.subs(nsym, 8)) - float(np.real(data[8][j]))) < 1e-8      # prediction check at n=8
    polys.append(poly)
cA, cB, cC, cD, cV = polys
print("fitted (checked at n=8):  cA =", cA, "  cB =", cB, "  cC =", cC, "  cD =", cD, "  cV =", cV)

d = 4 - 2 * eps; Dl = sp.Symbol('Delta', positive=True)
tad = lambda a, b: sp.gamma(a + d / 2) * sp.gamma(b - a - d / 2) / ((4 * sp.pi) ** (d / 2) * sp.gamma(d / 2) * sp.gamma(b)) * Dl ** (d / 2 + a - b)
cont = lambda c: c.subs(nsym, -2 * eps)
# Route A.  A = (-ie)^2 (-i)^2 (2i) * [cA/d] * int l^2/(l^2+D)^3 * [int 2dxdy = 1]   * g5 qslash
A = sp.limit(sp.simplify((-sp.I * e) ** 2 * (-sp.I) ** 2 * 2 * sp.I * cont(cA) / d * tad(1, 3)), eps, 0)
# B = (2ie)(-ie)(-i) cB * int_0^1 dx (1-x) int 1/(l^2+D)^2 * g5 pslash ;  C = (-ie)(-i)(2ie) cC * (1/2) B0 * g5 p'slash
B = sp.limit(sp.simplify((2 * sp.I * e) * (-sp.I * e) * (-sp.I) * cont(cB) * sp.Rational(1, 2) * tad(0, 2)), eps, 0)
C = sp.limit(sp.simplify((-sp.I * e) * (-sp.I) * (2 * sp.I * e) * cont(cC) * sp.Rational(1, 2) * tad(0, 2)), eps, 0)
print("Route A:  A =", A, "* g5 q ;  B =", B, "* g5 p ;  C =", C, "* g5 p'")
assert sp.simplify(B + C) == 0          # so B g5 p + C g5 p' = C g5 q
tot = sp.simplify(A + C)
alpha = e ** 2 / (4 * sp.pi)
print("   A + B + C = (", sp.simplify(tot / sp.I / (alpha / sp.pi)), ") * (alpha/pi) * i g5 qslash      [tree d.j5 vertex = i g5 qslash]")
assert sp.simplify(tot - sp.I * alpha / sp.pi) == 0
print("   share of the fermion-bilinear vertex (diagram A):", sp.simplify(A / tot), "; of the psibar-A-psi vertices (B+C):", sp.simplify(C / tot))
# Route B.  Lambda_A - Lambda_V g5 = (-ie)^2 (-i)^2 [cD/d] int l^2/(l^2+D)^3 * gbar^mu g5
LD = sp.limit(sp.simplify((-sp.I * e) ** 2 * (-sp.I) ** 2 * cont(cD) / d * tad(1, 3)), eps, 0)
print("Route B:  Lambda_A^mu - Lambda_V^mu g5 = (", sp.simplify(LD / (alpha / sp.pi)), ") * (alpha/pi) * gbar^mu g5   =>  Z5 = 1 -", sp.simplify(LD / (alpha / sp.pi)), "* alpha/pi")
assert sp.simplify(LD - alpha / sp.pi) == 0
print("   Larin hep-ph/9302240 eq.(z5): Z5^ns = 1 + a(-4 C_F), a = alpha_s/(4pi);  QED (C_F=1): 1 - alpha/pi.   AGREES (both routes).")

# Route C: tower picture for diagram A.  At fixed khat^2 = s the 4D integral is the convergent massive triangle
#   A(s) = -2 i e^2 (2-n) g5 q * s * I3(s),   I3(s) = int d^4k/(2pi)^4 1/((k^2+s)((k+p)^2+s)((k+p')^2+s)),
# and int dmu_eps(s) [s I3(s)] -> 0 - lim_{s->oo} s I3(s) = -1/(32 pi^2).
from mpmath import mp, mpf, quad, pi as PI
mp.dps = 20
p_ = [mpf("0.3"), mpf("-1.1"), mpf("0.7"), mpf("0.4")]; pp_ = [mpf("-0.5"), mpf("0.9"), mpf("1.2"), mpf("0.1")]
dot = lambda a, b: sum(u * v for u, v in zip(a, b))
def sI3(s):
    f = lambda xx, yy: 1 / (xx * dot(p_, p_) + yy * dot(pp_, pp_) - dot([xx * a + yy * b for a, b in zip(p_, pp_)], [xx * a + yy * b for a, b in zip(p_, pp_)]) + s)
    return s * quad(lambda xx: quad(lambda yy: f(xx, yy), [0, 1 - xx]), [0, 1]) / (16 * PI ** 2)
print("Route C:  32 pi^2 * s I3(s) at s = 1e-4, 1, 1e2, 1e4, 1e6:", ", ".join(f"{float(32 * PI**2 * sI3(mpf(s))):.6f}" for s in (1e-4, 1, 1e2, 1e4, 1e6)))
print("   => diagram A = -(decoupling limit of a 4D triangle with heavy fermion AND heavy photon, 2m g5 insertion): reproduces A exactly.")
print("   B, C are n x (log-divergent 4D integral): no fixed-mass 4D meaning; they carry the other half of Z5 - 1.")
print("ALL REFEREE Z5 CHECKS PASSED")
