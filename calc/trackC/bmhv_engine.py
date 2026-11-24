"""Minimal one-loop BMHV engine (track C).

Conventions (those of Belusca-Maito et al. 2109.11042): Minkowski, mostly minus,
d = 4 - 2 eps, nhat = d - 4 = -2 eps, gamma5 = i g0 g1 g2 g3, P_R = (1+g5)/2,
fermion propagator i kslash/k^2, tr 1 = 4.

Gamma algebra: explicit 8x8 matrices for the 6-dimensional Clifford algebra with signature
(+,-,-,-,-,-); directions 0..3 are "barred", 4,5 ("h1","h2") are two evanescent directions.
Any BMHV trace with external hatted momenta along h1 and the loop momentum
lhat = (lh1, lh2) is a polynomial identity valid for every nhat >= 2, so the explicit
realization gives the exact d-dimensional numerator.  The dependence on d then enters only via
  (i)  the angular average over lhat in nhat dimensions,
  (ii) the split radial integral  int d^dl (lbar^2)^a (lhat^2)^b / (l^2-Delta)^m ,
  (iii) explicit sums over evanescent Lorentz indices (see hat_index_sum).
All three are done analytically in eps below.

Overall factor convention: every integral is returned in units of
     i/(16 pi^2) * (4 pi)^eps * Gamma(1+eps)
(i.e. 1/eps here is the MSbar-like pole; local finite parts are unaffected).
"""
import sympy as sp
from functools import reduce

eps = sp.Symbol('eps')
nhat = -2*eps
I = sp.I

# ---------------------------------------------------------------- gamma matrices
def _kron(*ms):
    return reduce(lambda a, b: sp.kronecker_product(a, b), ms)

_sx = sp.Matrix([[0, 1], [1, 0]]); _sy = sp.Matrix([[0, -I], [I, 0]]); _sz = sp.Matrix([[1, 0], [0, -1]])
_1 = sp.eye(2)
# Euclidean hermitian generators of Cl(6)
_E = [_kron(_sx, _1, _1), _kron(_sy, _1, _1), _kron(_sz, _sx, _1), _kron(_sz, _sy, _1),
      _kron(_sz, _sz, _sx), _kron(_sz, _sz, _sy)]
# Minkowski contravariant gamma^mu: gamma^0 = E0, gamma^j = i E_j  (so (gamma^j)^2 = -1)
GAM = [_E[0]] + [I*_E[j] for j in range(1, 6)]
ETA = [1, -1, -1, -1, -1, -1]
ONE = sp.eye(8)
G5 = I*GAM[0]*GAM[1]*GAM[2]*GAM[3]
PR = (ONE + G5)/2
PL = (ONE - G5)/2

def g_up(mu):
    """gamma^mu (contravariant), mu = 0..5"""
    return GAM[mu]

def g_dn(mu):
    return ETA[mu]*GAM[mu]

def slash(v):
    """v: list of 6 contravariant components -> v_mu gamma^mu"""
    return sum((ETA[m]*v[m]*GAM[m] for m in range(6) if v[m] != 0), sp.zeros(8))

def tr(M):
    """trace normalised to tr 1 = 4"""
    return sp.expand(M.trace()/2)

# ---------------------------------------------------------------- loop momentum symbols
l0, l1, l2, l3, lh1, lh2 = sp.symbols('l0 l1 l2 l3 lh1 lh2')
LBAR = [l0, l1, l2, l3]
def lvec(two_hat=False):
    return [l0, l1, l2, l3, lh1, lh2 if two_hat else 0]

def _dfact(n):  # (n-1)!! for even n
    r = 1
    for k in range(1, n, 2):
        r *= k
    return r

def _gamma_ratio(j):
    """Gamma(j+eps)/Gamma(1+eps) as a rational function of eps (j integer)."""
    if j >= 1:
        r = sp.Integer(1)
        for i in range(1, j):
            r *= (i + eps)
        return r
    r = sp.Integer(1)
    for i in range(0, -j + 1):
        r *= (eps - i)
    return 1/r

def J(a, b, m, Delta):
    """int d^dl/(2pi)^d (lbar^2)^a (lhat^2)^b/(l^2-Delta)^m  in units i/(16pi^2)(4pi)^eps Gamma(1+eps)."""
    s = a + b
    poch = sp.Integer(1)
    for i in range(b):
        poch *= (-eps + i)          # (nhat/2)_b
    return ((-1)**(s + m)*sp.factorial(a + 1)*poch*_gamma_ratio(m - s - 2)/sp.factorial(m - 1)
            * Delta**(2 + s - m)*DeltaEps(Delta))

class DeltaEps(sp.Function):
    """placeholder for Delta^(-eps); expanded later as 1 - eps*log(Delta) + ..."""
    pass

def loop_integrate(N, m, Delta, average_hat=False):
    """Integrate polynomial numerator N(l) over l with denominator (l^2-Delta)^m.

    average_hat=False: lhat lies along h1 only and no external hatted vectors are present,
                       so lh1^2 == -lhat^2 exactly (no averaging needed).
    average_hat=True : lhat=(lh1,lh2), external hats along h1; N depends on lhat via
                       lhat.phat and lhat^2: eliminate lh2^2 = Lh - lh1^2 and average lh1^k
                       over the nhat-dimensional sphere.
    """
    Lh = sp.Symbol('Lh_')
    N = sp.expand(N)
    if average_hat:
        P = sp.Poly(N, lh2)
        N2 = 0
        for (k,), c in P.terms():
            if k % 2:
                # odd powers of a perpendicular component cannot appear
                assert sp.expand(c) == 0, "odd power of lh2"
                continue
            N2 += c*(Lh - lh1**2)**(k//2)
        N = sp.expand(N2)
    P = sp.Poly(N, l0, l1, l2, l3, lh1, Lh)
    res = 0
    for (a0, a1, a2, a3, b, c), coeff in P.terms():
        ex = (a0, a1, a2, a3)
        if any(e % 2 for e in ex) or b % 2:
            continue
        A = sum(ex)//2
        fac = sp.Integer(1)
        for e, sgn in zip(ex, ETA[:4]):
            fac *= _dfact(e)*sgn**(e//2)
        den = sp.Integer(1)
        for j in range(A):
            den *= (4 + 2*j)
        fac = fac/den
        B = b//2 + c
        if average_hat:
            hden = sp.Integer(1)
            for j in range(b//2):
                hden *= (nhat + 2*j)
            fac *= _dfact(b)/hden
        fac *= (-1)**B              # Lh^B = (-lhat^2)^B
        res += coeff*fac*J(A, B, m, Delta)
    return res

def expand_eps(expr, order=0):
    """Laurent-expand in eps up to eps^order, turning DeltaEps(D) into exp(-eps log D)."""
    expr = sp.sympify(expr).replace(DeltaEps, lambda D: sp.exp(-eps*sp.log(D)))
    return sp.series(expr, eps, 0, order + 1).removeO()

_series_cache = {}
def _laurent(pref, kmax):
    """Laurent coefficients {power: coeff} of a rational function of eps, up to eps^kmax."""
    key = (pref, kmax)
    if key not in _series_cache:
        ser = sp.series(pref, eps, 0, kmax + 1).removeO()
        ser = sp.expand(ser)
        d = {}
        for term in sp.Add.make_args(ser):
            c, e = term.as_coeff_exponent(eps)
            d[int(e)] = d.get(int(e), 0) + c
        _series_cache[key] = d
    return _series_cache[key]

def loop_integrate_series(N, m, Delta, logDelta, average_hat=False):
    """Same integral as loop_integrate, but returned directly as a Laurent polynomial in eps
    truncated at eps^0, with Delta^(-eps) = exp(-eps*logDelta).  N may depend polynomially on eps.
    (Fast path; c01 uses the slow generic path as an independent cross-check of this one.)"""
    Lh = sp.Symbol('Lh_')
    N = sp.expand(N)
    if N == 0:
        return sp.Integer(0)
    if average_hat:
        P = sp.Poly(N, lh2); N2 = 0
        for (k,), c in P.terms():
            if k % 2:
                assert sp.expand(c) == 0, "odd power of lh2"
                continue
            N2 += c*(Lh - lh1**2)**(k//2)
        N = sp.expand(N2)
    P = sp.Poly(N, l0, l1, l2, l3, lh1, Lh, eps)
    res = 0
    for (a0, a1, a2, a3, b, c, e), coeff in P.terms():
        ex = (a0, a1, a2, a3)
        if any(q % 2 for q in ex) or b % 2:
            continue
        A = sum(ex)//2
        fac = sp.Integer(1)
        for q, sgn in zip(ex, ETA[:4]):
            fac *= _dfact(q)*sgn**(q//2)
        for j in range(A):
            fac = fac/(4 + 2*j)
        B = b//2 + c
        if average_hat:
            for j in range(b//2):
                fac = fac/(nhat + 2*j)
            fac *= _dfact(b)
        fac *= (-1)**B
        s_ = A + B
        poch = sp.Integer(1)
        for i in range(B):
            poch *= (-eps + i)
        pref = fac*(-1)**(s_ + m)*sp.factorial(A + 1)*poch*_gamma_ratio(m - s_ - 2)/sp.factorial(m - 1)
        lau = _laurent(sp.cancel(pref), 2)
        Dp = Delta**(2 + s_ - m)
        for k, ck in lau.items():
            tot = k + e
            # eps^tot * (1 - eps*logDelta + eps^2 logDelta^2/2)
            if tot == 0:
                res += coeff*ck*Dp
            elif tot == -1:
                res += coeff*ck*Dp*(1/eps - logDelta)
            elif tot == -2:
                res += coeff*ck*Dp*(1/eps**2 - logDelta/eps + logDelta**2/2)
            elif tot < -2:
                raise ValueError("pole of order > 2")
    return res

def hat_index_sum(f):
    """sum over an evanescent Lorentz index a of f(gamma^a, gamma_a) when everything else in
    the expression lives in the barred directions and h1:  f(h1) + (nhat-1) f(h2)."""
    return f(g_up(4), g_dn(4)) + (nhat - 1)*f(g_up(5), g_dn(5))

def bar_index_sum(f):
    return sum((f(g_up(m), g_dn(m)) for m in range(4)), sp.zeros(8))


U_, V_ = sp.symbols('u_ v_')      # stand for log(x), log(1-x)
def feynman_int01(expr, x):
    """int_0^1 dx of an expression polynomial in x and at most linear in U_=log x, V_=log(1-x),
    using  int x^a = 1/(a+1),  int x^a log x = -1/(a+1)^2,  int x^a log(1-x) = -H_{a+1}/(a+1).
    The expression is first cancelled so that negative powers of x(1-x) coming from
    Delta^(negative) are removed against the numerator (asserted)."""
    r = sp.cancel(sp.together(expr))
    num, den = sp.fraction(r)
    assert not den.has(x), den
    P = sp.Poly(sp.expand(num), x, U_, V_)
    out = 0
    for (a, i, j), c in P.terms():
        if (i, j) == (0, 0):
            out += c/(a + 1)
        elif (i, j) == (1, 0):
            out += -c/sp.Integer(a + 1)**2
        elif (i, j) == (0, 1):
            out += -c*sp.harmonic(a + 1)/(a + 1)
        else:
            raise ValueError("log^2 terms not implemented")
    return sp.expand(out/den)
