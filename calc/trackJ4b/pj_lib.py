"""Track J4b: independent second code for the photon result of the J4 mode rule (claim B9).

Everything here is written from scratch (python/sympy); no Track H / Track J4 / refJ4 code or term lists are used.

Conventions (derived in derivation/trackB/trackB_photon_secondcode.tex, Sec. 2):
  Minkowski, d = 4 - 2 eps, k = kbar + khat, khat^2 = h = -mu^2, k^2 = kbar^2 + h.
  Measure per loop e^{eps gE} d^d k/(i pi^{d/2}); couplings a = e^2/16pi^2.
  Pi^{mu nu} = -(1/2) a  int tr[...]           (one loop, 1/2 from P_R)
             = -(1/2) a^2 int int tr[...] D_ss'  (two loops; extra loop factor +a)
  photon numerator D_ss' = gbar_ss' - (1-xi) qbar_s qbar_s'/q^2, all numerators 4D (BMHV chiral model).
  Kinetic counterterm c psibar i dslash-bar P_R psi: propagator times (-c kbar^2/k^2); vertex counterterm +c.
  N = p_mu p_nu Pi^{mu nu} / pbar^4  (units a^2); one loop gives N1 = -1/3 (Paper I: -1/6 TrY^2 Abar dbar^2 Abar).

Symbols for 4D scalar products: kk=kbar^2, kl=kbar.lbar, kp=kbar.p, ll=lbar^2, lp=lbar.p, pp=p^2.
"""
import sympy as sp
from functools import lru_cache

eps, dl, xi, t, x = sp.symbols('eps delta xi t x')
kk, kl, kp, ll, lp, pp = sp.symbols('kk kl kp ll lp pp')
u, v, w = sp.symbols('u v w')          # lbar'.p, lbar'.kbar, lbar'^2 after the Feynman shift
z2 = sp.Symbol('zeta2')
d = 4 - 2*eps
D = 4 - 2*dl                            # auxiliary dimension of the outer (4D) integral
h = sp.Integer(-1)                      # khat^2 = -mu^2 at mu = 1

# ---------------- 4D Dirac traces of slashed vectors (own recursion) ----------------
_dots = {('k', 'k'): kk, ('k', 'l'): kl, ('k', 'p'): kp, ('l', 'l'): ll, ('l', 'p'): lp, ('p', 'p'): pp}
def dot(a, b):
    """a, b: dicts {basis: coeff} over basis k, l, p (all 4D projected)."""
    s = 0
    for i, ci in a.items():
        for j, cj in b.items():
            s += ci*cj*_dots[tuple(sorted((i, j)))]
    return sp.expand(s)
def vec(**kw): return {k_: sp.Integer(c) for k_, c in kw.items()}
def tr(vs):
    """tr[a1slash ... a2nslash] in 4D, tr 1 = 4."""
    if len(vs) == 0: return sp.Integer(4)
    if len(vs) % 2: return sp.Integer(0)
    a, rest = vs[0], vs[1:]
    s = 0
    for j in range(len(rest)):
        s += (-1)**j * dot(a, rest[j]) * tr(rest[:j] + rest[j+1:])
    return sp.expand(s)

# ---------------- Gamma-function helpers: Gamma(n + c*eps + e*delta) / Gamma(1 + c*eps + e*delta) ----------------
def gshift(n, z):
    """Gamma(n+z)/Gamma(1+z) as a rational function of z, n integer."""
    r = sp.Integer(1)
    if n >= 1:
        for i in range(1, n): r *= (i + z)
    else:
        for i in range(n, 1): r /= (i + z)
    return r

# ---------------- d-dim angular average via the Laplacian on f(u,v,w) ----------------
@lru_cache(maxsize=None)
def box_pow(i, j, k_, m):
    """box^m acting on u^i v^j w^k (box = 4D Laplacian in lbar'), with grad u = p, grad v = kbar, grad w = 2 lbar'."""
    f = u**i * v**j * w**k_
    for _ in range(m):
        f = sp.expand(pp*sp.diff(f, u, 2) + 2*kp*sp.diff(f, u, v) + kk*sp.diff(f, v, 2)
                      + 4*u*sp.diff(f, u, w) + 4*v*sp.diff(f, v, w) + 4*w*sp.diff(f, w, 2) + 8*sp.diff(f, w))
    return f

def avg_mono(i, j, k_, dim):
    """<u^i v^j w^k> = (l'^2)^m * avg_mono ; returns (m, coefficient)."""
    deg = i + j + 2*k_
    if deg % 2: return None
    m = deg//2
    den = 2**m * sp.factorial(m)
    for r in range(m): den *= (dim + 2*r)
    return m, box_pow(i, j, k_, m)/den

# ---------------- massless d-dim bubble with 4D-only numerator ----------------
def bubble(num, a, b, E, mE2sym):
    """int e^{eps gE} d^d l/(i pi^{d/2}) num(kl, lp, ll) / [ (l^2)^a ((l-E)^2)^b ],
    E = alpha*k + beta*p (d-dim k allowed: only its bar part enters numerators).
    Returns list of (coefficient, exponent e) meaning coefficient * (-E^2)^e, coefficient in units of
    Bfac = e^{eps gE} Gamma(1+eps) Gamma(1-eps)^2/Gamma(1-2 eps)."""
    if a <= 0 or b <= 0: return []          # scaleless
    al, be = E
    Ek = al*kk + be*kp; Ep = al*kp + be*pp; EE = al**2*kk + 2*al*be*kp + be**2*pp
    sh = sp.expand(num.subs({kl: v + x*Ek, lp: u + x*Ep, ll: w + 2*x*(al*v + be*u) + x**2*EE}, simultaneous=True))
    N = a + b
    out = {}
    P = sp.Poly(sh, u, v, w, x)
    for (i, j, k_, r), c in P.terms():
        am = avg_mono(i, j, k_, d)
        if am is None: continue
        m, avc = am
        e = 2 - eps + m - N                 # exponent of Delta
        # (-1)^{a+b} Gamma(N)/(Gamma a Gamma b) * (-1)^m Gamma(m+d/2)Gamma(N-m-d/2)/(Gamma(d/2)Gamma(N))
        #   * Gamma(b+r+e)Gamma(a+e)/Gamma(a+b+r+2e)
        pref = sp.Integer(-1)**(N + m) / (sp.factorial(a-1)*sp.factorial(b-1))
        g1 = sp.Integer(1)
        for q in range(m): g1 *= (2 - eps + q)          # Gamma(m+d/2)/Gamma(d/2)
        g2 = gshift(N - m - 2, eps)                      # Gamma(N-m-2+eps)/Gamma(1+eps)
        g3 = gshift(b + r + 2 + m - N, -eps)             # / Gamma(1-eps)
        g4 = gshift(a + 2 + m - N, -eps)
        g5 = gshift(a + b + r + 4 + 2*m - 2*N, -2*eps)   # / Gamma(1-2eps)
        coef = pref*g1*g2*g3*g4/g5 * c * avc
        ee = m - N                                       # (-E^2)^{2 - eps + ee}
        out[ee] = out.get(ee, 0) + coef
    return [(sp.expand(cv), ee) for ee, cv in out.items()]

def bfac_series():
    # e^{eps gE}Gamma(1+eps)Gamma(1-eps)^2/Gamma(1-2eps) = exp(-zeta2 eps^2/2 + O(eps^3))
    return 1 - z2*eps**2/2

# ---------------- outer 4D integral at fixed mode mass mu = 1 ----------------
def outer(poly, c_int, j):
    """int d^D kbar/(i pi^{D/2}) poly(kk, kp, pp) * (-Dk)^{-(c_int + j eps)},  -Dk = mu^2 - kk, mu = 1.
    Angular average over kbar in D dims, radial Euclidean integral.  Returns rational in (eps, delta) times
    [Gamma(1+delta+j eps)/Gamma(1+j eps)] (dropped; checked that the delta pole cancels in each sum)."""
    res = 0
    P = sp.Poly(sp.expand(poly), kk, kp)
    for (mk, mp_), c in P.terms():
        if mp_ % 2: continue
        i = mp_//2
        ang = sp.factorial2(2*i - 1) if i > 0 else 1
        for r in range(i): ang = ang / (D + 2*r)
        m = mk + i                                       # power of kk after angular average
        c_ = c*ang*pp**i
        # (-1)^m Gamma(m+D/2)Gamma(c-m-D/2)/(Gamma(D/2)Gamma(c))
        g1 = sp.Integer(1)
        for q in range(m): g1 *= (2 - dl + q)
        g2 = gshift(c_int - m - 2, dl + j*eps)           # Gamma(c_int-m-2+delta+j eps)/Gamma(1+delta+j eps)
        g3 = gshift(c_int, j*eps)                        # Gamma(c_int + j eps)/Gamma(1+ j eps)
        res += sp.Integer(-1)**m * g1*g2/g3 * c_
    return res

def taylor_den(base, lin, quad, a, order):
    """(base + t*lin + t^2*quad)^(-a) = sum_j binom(-a,j) (t lin + t^2 quad)^j base^(-a-j); returns list of
    (poly in t, extra power of base) up to t^order."""
    outl = []
    for jj in range(order + 1):
        c = sp.binomial(-a, jj)
        pj = sp.expand((t*lin + t**2*quad)**jj)
        pj = sum(pj.coeff(t, q)*t**q for q in range(order + 1))
        if pj != 0: outl.append((c*pj, a + jj))
    return outl

def tcoeff(expr, n):
    return sp.expand(expr).coeff(t, n)
