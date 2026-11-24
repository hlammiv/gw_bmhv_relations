"""SC6: tensor decompositions of the projected results (Minkowski conventions, pbar^2 = -1, i.e. Euclidean 1).
Projections in run.py are applied in Minkowski space; FORM returns them with all scalar products in Euclidean
variables (PH = phat_E^2, PR = (phat.rhat)_E, RR = rhat_E^2, each = - its Minkowski value)."""
import sympy as sp

ep, xi, L = sp.symbols('ep xi L')
z3 = sp.Symbol('z3')
PH, PR, RR = sp.symbols('PH PR RR')
I = sp.I
COLS = {'colS2C2': 'C2S2', 'colS2CA': 'CAS2', 'colS2': 'S2', 'colCA': 'CA'}
cC2, cCA, cS2 = sp.symbols('cC2 cCA cS2')


def colour_split(e):
    """map the colour symbols (incl. counterterm colour symbols) to the monomials C2S2, CAS2, S2, CA"""
    e = sp.expand(e)
    s = {k: sp.Symbol(v) for k, v in COLS.items()}
    e = e.subs(s)
    C2S2, CAS2, S2, CA = sp.symbols('C2S2 CAS2 S2 CA')
    e = sp.expand(e.subs({cC2 * S2: C2S2}).subs({cCA * S2: CAS2}).subs({cS2 * CA: CAS2}))
    e = sp.expand(e.subs({S2 * cC2: C2S2, S2 * cCA: CAS2, CA * cS2: CAS2}))
    out = {}
    for m in (C2S2, CAS2, S2, CA):
        out[str(m)] = sp.expand(e.coeff(m))
    rest = sp.expand(e - sum(sp.Symbol(k) * v for k, v in out.items()))
    assert rest == 0, rest
    return out


def ser(e, lo=-2, hi=0):
    e = sp.expand(sp.series(sp.expand(e), ep, 0, hi + 1).removeO())
    return sp.expand(sum(e.coeff(ep, k) * ep ** k for k in range(lo, hi + 1)))


def withL(res, loops):
    """multiply by (-pbar^2/mu^2)^(-loops ep) = exp(-loops ep L)"""
    return sp.expand(res * sp.series(sp.exp(-loops * ep * L), ep, 0, 4).removeO())


def gg(proj, d):
    """proj: dict 'Pg','Ppp' (and 'Phh','Phb','Pbh' for phat runs) of X = i Pi.  d = metric trace (4 or 4-2ep).
    Returns dict a1..a7 (phat runs) or T, N."""
    X = {k: sp.expand(v / I) for k, v in proj.items()}
    out = {}
    pg0 = X['Pg'].coeff(PH, 0)
    pp0 = X['Ppp'].coeff(PH, 0)
    # Pg = -d (a1 pbar^2 + ...) + a2 pbar^2 ; Minkowski pbar^2 = -1 -> Pg0 = d a1 - a2 ; Ppp0 = a2 - a1
    a1 = (pg0 + pp0) / (d - 1)
    a2 = a1 + pp0
    out['T'] = a1
    out['N'] = pp0
    if 'Phh' in X:
        # O(phat^2), Minkowski phat^2 = -PH: Pg = d a1 - a2 + PH (d a3 - n), Ppp = a2 - a1 + PH(n - a3)
        pg1 = X['Pg'].coeff(PH, 1)
        pp1 = X['Ppp'].coeff(PH, 1)
        a3 = (pg1 + pp1) / (d - 1)
        nl = pp1 + a3
        out['a3'] = a3
        out['nl_bb'] = nl
        hh = X['Phh']
        out['a4'] = -hh.coeff(RR, 1).coeff(PH, 0).coeff(PR, 0)
        out['a5'] = -hh.coeff(RR, 1).coeff(PH, 1).coeff(PR, 0)
        out['a6'] = hh.coeff(PR, 2).coeff(RR, 0).coeff(PH, 0)
        out['a7'] = X['Phb'].coeff(PR, 1)
        out['a7t'] = X['Pbh'].coeff(PR, 1)
        rest_hh = sp.expand(hh - (-out['a4'] * RR - out['a5'] * RR * PH + out['a6'] * PR ** 2))
        out['hh_rest'] = rest_hh
        out['hb_rest'] = sp.expand(X['Phb'] - out['a7'] * PR)
    return out


def ggg(proj, n):
    """proj: dict P1..P4 of X (colour-projected, X^{abc} = c f^{abc}); n = metric trace.
    Returns F_A, F_B1, F_B2, F_C (ratios to the Peskin tree: A = 2, B1 = B2 = -1, C = 0)."""
    s = -1
    M = sp.Matrix([[n * s, s, s, s], [s, n * s, s, s], [s, s, n * s, s], [s * s, s * s, s * s, s * s]])
    P = sp.Matrix([sp.expand(proj[k]) for k in ('P1', 'P2', 'P3', 'P4')])
    sol = M.LUsolve(P)
    A, B1, B2, C = [sp.expand(sp.simplify(x)) for x in sol]
    return {'FA': A / 2, 'FB1': -B1, 'FB2': -B2, 'FC': C}
