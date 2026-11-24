"""
Track M2: one-loop BMHV tools in python (no FORM / FeynCalc).

Conventions (as Track H / Track M): metric (+,-,-,-), d = 4-2e, n_h = d-4 = -2e,
gamma5 = i g0 g1 g2 g3, eps^{0123} = +1, Tr(g5 g^a g^b g^c g^d) = -4i eps^{abcd}.
Vertex  i e Y gammabar^mu P_R, fermion  i qslash/q^2, photon -i g/k^2 (Feynman).
Measure [dl] = e^{e gamma_E} d^dl/(i pi^{d/2}); D_q = -q^2.  Then
  int d^dl/(2pi)^d f = i/(16 pi^2) int [dl] f  (MSbar factors absorbed).

All BMHV numerators of a right-handed loop are four-dimensional (P_R qslash P_L =
qbarslash P_L), so Dirac algebra is done with explicit 4x4 matrices on 4-vectors in a
frame; d enters through denominators and through the hat (evanescent) parts of scalar
products, which are integrated with exact O(d) moments (see hat_moment).
"""
import sympy as sp
from math import comb
from sympy.polys.rings import ring
from engine import FLD, DOM, e, u, G, vadd, vscale, vmul, series_of

# ------------------------------------------------------------------ Dirac matrices
I2 = sp.eye(2); Z2 = sp.zeros(2)
sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
def _blk(A, B, C, D):
    return sp.Matrix(sp.BlockMatrix([[A, B], [C, D]]))
GAM = [_blk(I2, Z2, Z2, -I2)] + [_blk(Z2, s, -s, Z2) for s in sig]   # gamma^mu (upper)
G5 = sp.I*GAM[0]*GAM[1]*GAM[2]*GAM[3]
PR = (sp.eye(4) + G5)/2
PL = (sp.eye(4) - G5)/2
METRIC = [1, -1, -1, -1]
GAMLOW = [METRIC[m]*GAM[m] for m in range(4)]                        # gamma_mu


def slash(v):
    """v given with upper components; slash = gamma^mu v_mu."""
    return sum((GAM[m]*METRIC[m]*v[m] for m in range(4)), sp.zeros(4))


def levi_up(a, b, c, d):
    return sp.LeviCivita(a, b, c, d)          # eps^{0123}=+1


def levi_low(a, b, c, d):
    return -sp.LeviCivita(a, b, c, d)         # eps_{0123}=-1


def check_trace_convention():
    t = (G5*GAM[0]*GAM[1]*GAM[2]*GAM[3]).trace()
    assert sp.simplify(t + 4*sp.I) == 0, t
    for m in range(4):
        for n in range(4):
            ac = GAM[m]*GAM[n] + GAM[n]*GAM[m]
            assert ac == 2*METRIC[m]*(1 if m == n else 0)*sp.eye(4)
    return True


# ------------------------------------------------------------------ polynomial ring
# loop variables: L2 = l^2, LK = l.k, U2 = uhat^2, UK = uhat.khat   (l = x k + u, u.k=0)
R1, L2, LK, U2, UK = ring("L2,LK,U2,UK", DOM)
EPS = FLD(e)
U = FLD(u)
NH = -2*EPS
DD = 4 - 2*EPS


def dfact(n):
    r = 1
    for i in range(n, 0, -2):
        r *= i
    return r


def hat_moment(gam, dl, KH, K2):
    """< (uhat.khat)^gam (uhat^2)^dl > over the direction of u in the (d-1)-dim space
    orthogonal to k, for fixed |u|^2 = r2; returns coefficient c such that
    moment = c * r2^m, m = gam/2 + dl.  KH = khat^2, K2 = k^2 (field elements)."""
    if gam % 2:
        return None
    m = gam//2 + dl
    rho = 1 - KH/K2
    gauss = 0
    for b in range(dl + 1):
        w = 1
        for i in range(dl - b):
            w *= (NH - 1 + 2*i)
        gauss += comb(dl, b)*dfact(gam + 2*b - 1)*rho**(gam//2 + b)*w
    if gam:
        gauss *= KH**(gam//2)
    den = 1
    for i in range(m):
        den *= (DD - 1 + 2*i)
    return gauss/den


def loop1(numer, pl, plk, KH, K2=-1):
    """int [dl] numer / (D_l^pl D_{l+k}^plk), pl, plk = (int, eps-coeff),
    numer in R1 (L2, LK, U2, UK) with FLD coefficients, external k^2 = K2 = -1
    (i.e. -k^2 = 1), khat^2 = KH.  Returns an engine value dict."""
    # 1) hat moments -> polynomial in L2, LK
    R2, A, B = ring("L2,LK", DOM)
    r2 = A - B**2/K2          # u^2 = l^2 - (l.k)^2/k^2
    out2 = R2.zero
    for (i, j, h, g), c in numer.terms():      # exponents of L2, LK, U2, UK
        if g % 2:
            continue
        mom = hat_moment(g, h, KH, K2)
        out2 += c*A**i*B**j*mom*r2**(g//2 + h)
    # 2) L2 = -D_l, LK = (-D_lk + D_l + D_k)/2 with D_k = -K2 = 1
    R3, Dl, Dlk = ring("Dl,Dlk", DOM)
    Dk = -K2
    res = R3.zero
    for (i, j), c in out2.terms():
        res += c*(-Dl)**i*((-Dlk + Dl + Dk)*FLD(1)/2)**j
    val = {}
    for (i, j), c in res.terms():
        g = G(pl[0] - i, pl[1], plk[0] - j, plk[1])
        if g:
            val = vadd(val, vscale(g, c))
    return val
