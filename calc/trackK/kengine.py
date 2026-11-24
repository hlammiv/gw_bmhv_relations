"""Track K engine: one-loop QCD corrections to four-quark operators on open fermion lines,
HV(BMHV) versus NDR, with explicit evanescent prescriptions.

Independent of calc/trackD (which uses explicit matrices): here the Clifford algebra Cl(D), D = 4+n,
is done combinatorially.  A product of distinct generators is a 'blade' e_S labelled by a bitmask S;
e_S e_T = sign(S,T) e_{S xor T}  (Euclidean, e_i^2 = 1).  gamma5 = e_0 e_1 e_2 e_3, which anticommutes
with e_0..e_3 (gbar) and commutes with e_4.. (ghat): the BMHV algebra, exactly.
All contraction identities are polynomial in n; they are evaluated at several even n and interpolated,
with one n held out as a check.

Kinematics/regulator (as in Track D, stated assumption): zero external momenta, common mass in the
denominators, Feynman gauge.  Each one-loop diagram is
      a_s * colour * s * (1/4)(1/eps + const) * [Dirac structure],     a_s = g^2/16 pi^2,
[this is also the 'Feynman rule for divergent parts' of Aebischer-Pesut 2208.10513 App. 'Loop Structures'].
A structure equal to (c0 + c1 eps) x tree structure gives the finite, regulator-independent
prescription-dependent term  colour * s * c1/4.

Classes for (psibar_1 G_A psi_2)(psibar_3 G_B psi_4):
  a1: g_al g_rho G_A g_rho g_al (x) G_B   (s=+1)     a2: same on the second line
  b : g_al g_rho G_A (x) g_al g_rho G_B   (s=-1)     b': G_A g_rho g_al (x) G_B g_rho g_al  (s=-1)
  c1: g_al g_rho G_A (x) G_B g_rho g_al   (s=+1)     c2: G_A g_rho g_al (x) g_al g_rho G_B  (s=+1)
Colour, with O = singlet-singlet and Ot = colour-crossed:
  <O > : a -> C_F O ;            b,b',c1,c2 -> (1/2)(Ot - O/N)
  <Ot> : a,b,b' -> (1/2)(O - Ot/N) ;   c1,c2 -> C_F Ot
"""
from fractions import Fraction as Fr
import itertools
import sympy as sp

nsym, eps, Nc, tau = sp.symbols('n epsilon N tau')
CF = (Nc**2 - 1) / (2 * Nc)
G5 = 0b1111


def bsign(S, T):
    s = 0
    S >>= 1
    while S:
        s += bin(S & T).count('1')
        S >>= 1
    return -1 if s & 1 else 1


def emul(a, b):
    out = {}
    for S, x in a.items():
        for T, y in b.items():
            k = S ^ T
            out[k] = out.get(k, 0) + bsign(S, T) * x * y
    return {k: v for k, v in out.items() if v != 0}


def eadd(a, b, f=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + f * v
    return {k: v for k, v in out.items() if v != 0}


ONE = {0: Fr(1)}
def gam(i): return {1 << i: Fr(1)}
def blade(idx):
    r = ONE
    for i in idx:
        r = emul(r, gam(i))
    return r
PL = {0: Fr(1, 2), G5: Fr(-1, 2)}
PR = {0: Fr(1, 2), G5: Fr(1, 2)}
PROJ = {'L': PL, 'R': PR}


# ---- tensors  X (x) Y : dict (S,T) -> coeff
def tprod(a, b, f=1):
    return {(S, T): f * x * y for S, x in a.items() for T, y in b.items()}


def tadd(t, u, f=1):
    out = dict(t)
    for k, v in u.items():
        out[k] = out.get(k, 0) + f * v
    return {k: v for k, v in out.items() if v != 0}


def tact(t, L1=None, R1=None, L2=None, R2=None):
    """(L1 X R1) (x) (L2 Y R2) with single-blade multipliers (mask) for speed."""
    out = {}
    for (S, T), v in t.items():
        s = 1
        if L1 is not None:
            s *= bsign(L1, S); S = L1 ^ S
        if R1 is not None:
            s *= bsign(S, R1); S = S ^ R1
        if L2 is not None:
            s *= bsign(L2, T); T = L2 ^ T
        if R2 is not None:
            s *= bsign(T, R2); T = T ^ R2
        out[(S, T)] = out.get((S, T), 0) + s * v
    return {k: v for k, v in out.items() if v != 0}


def tscale_blades(t, sgn):
    return {k: sgn * v for k, v in t.items()}


CLASSES = ('a1', 'a2', 'b', "b'", 'c1', 'c2')
SIGN = {'a1': 1, 'a2': 1, 'b': -1, "b'": -1, 'c1': 1, 'c2': 1}


def one_loop_structures(W, D, gluon_dim=None):
    """Dirac structures of the six classes for the tensor W.  gluon_dim = 4 restricts the gluon index
    alpha to the four physical dimensions ('4D gauge vertex' variant); the loop-momentum index rho
    always runs over D."""
    ga = range(D if gluon_dim is None else gluon_dim)
    res = {c: {} for c in CLASSES}
    for al in ga:
        for rho in range(D):
            if al == rho:
                A = 0; sA = 1; sB = 1
            else:
                A = (1 << al) | (1 << rho)
                sA = bsign(1 << al, 1 << rho)          # e_al e_rho = sA e_A
                sB = bsign(1 << rho, 1 << al)          # e_rho e_al = sB e_A
            res['a1'] = tadd(res['a1'], tact(W, L1=A, R1=A), sA * sB)
            res['a2'] = tadd(res['a2'], tact(W, L2=A, R2=A), sA * sB)
            res['b'] = tadd(res['b'], tact(W, L1=A, L2=A), sA * sA)
            res["b'"] = tadd(res["b'"], tact(W, R1=A, R2=A), sB * sB)
            res['c1'] = tadd(res['c1'], tact(W, L1=A, R2=A), sA * sB)
            res['c2'] = tadd(res['c2'], tact(W, R1=A, L2=A), sB * sA)
    return res


# ---- operators -------------------------------------------------------------------------------
def op_hv(kind, X, Y):
    """HV operators: strictly four-dimensional Dirac structures, projectors in place."""
    PX, PY = PROJ[X], PROJ[Y]
    t = {}
    if kind == 'S':
        return tprod(PX, PY)
    if kind == 'V':
        for m in range(4):
            t = tadd(t, tprod(emul(gam(m), PX), emul(gam(m), PY)))
        return t
    if kind == 'T':                     # sigma_{mu nu} (x) sigma^{mu nu}, sigma = (i/2)[g,g]
        for m in range(4):
            for r in range(4):
                if m != r:
                    b = blade([m, r])
                    t = tadd(t, tprod(emul(b, PX), emul(b, PY)), -1)
        return t
    raise ValueError


def op_ndr(kind, D):
    """gamma5-free d-dimensional structures; the chirality label (X,Y) is carried separately
    (anticommuting gamma5 on open lines: projectors stay at the right end of each string)."""
    t = {}
    if kind == 'S':
        return tprod(ONE, ONE)
    if kind == 'V':
        for m in range(D):
            t = tadd(t, tprod(gam(m), gam(m)))
        return t
    if kind == 'T':
        for m in range(D):
            for r in range(D):
                if m != r:
                    b = blade([m, r])
                    t = tadd(t, tprod(b, b), -1)
        return t
    raise ValueError


# ---- four-dimensional basis --------------------------------------------------------------------
BASIS4 = {}
for X in 'LR':
    for Y in 'LR':
        BASIS4['S' + X + Y] = op_hv('S', X, Y)
        BASIS4['V' + X + Y] = op_hv('V', X, Y)
    BASIS4['T' + X + X] = op_hv('T', X, X)
NAMES4 = list(BASIS4)
_keys = sorted({k for b in BASIS4.values() for k in b})
_A = sp.Matrix([[sp.Rational(BASIS4[nm].get(k, 0)) for nm in NAMES4] for k in _keys])
_G = (_A.T * _A)
_Ginv = _G.inv()


def decompose4(t):
    """exact decomposition of a four-dimensional invariant tensor on the 10 structures; asserts closure."""
    assert all(S < 16 and T < 16 for S, T in t)
    assert all(k in _keys for k in t), "structure outside the 4D invariant basis"
    v = sp.Matrix([sp.nsimplify(t.get(k, 0)) for k in _keys])
    sol = _Ginv * (_A.T * v)
    assert sp.simplify(_A * sol - v) == sp.zeros(len(_keys), 1), "not in span of 4D basis"
    return {nm: sp.nsimplify(c) for nm, c in zip(NAMES4, sol) if c != 0}


def interp_dicts(dd):
    """dd: {n: {key: Fraction}} -> {key: polynomial in nsym}; largest n held out as a check."""
    ns = sorted(dd)
    keys = set().union(*[set(d) for d in dd.values()])
    out = {}
    for k in keys:
        pts = [(n, sp.Rational(dd[n].get(k, 0))) for n in ns]
        p = sp.expand(sp.interpolate(pts[:-1], nsym))
        assert sp.expand(p.subs(nsym, pts[-1][0]) - pts[-1][1]) == 0, (k, pts)
        if p != 0:
            out[k] = p
    return out


def hv_parts(t):
    """split a D-dim tensor into M0 (no hats) and M2 (coefficient of e_4 e_5 (x) e_4 e_5);
    with the canonical blade ordering e_S = e_{bar part} e_{hat part}."""
    M0, M2 = {}, {}
    for (S, T), v in t.items():
        hs, ht = S >> 4, T >> 4
        assert hs == ht, "hat parts on the two lines must coincide (O(n) invariance)"
        if hs == 0:
            M0[(S, T)] = v
        elif hs == 0b11:
            M2[(S & 15, T & 15)] = v
    return M0, M2


NS_HV = (4, 6, 8, 10)


def hv_one_loop(kind, X, Y, gluon_dim=None, ns=NS_HV):
    """returns {class: (x, y)}: x = 4D decomposition of the hat-free part M0 (polynomials in n),
    y = 4D decomposition of M2.  Physical projection with parameter tau:
          sum_{a,b} ghat^a ghat^b G (x) ghat_a ghat_b G' = tau n G (x) G' + evanescent
          =>  c(tau) = x - (1-tau) (n/2) y .
    tau = 0: Naterop-Stoffer (B-conserving sector);  tau = 1: antisymmetrized (Dugan-Grinstein-like)."""
    W = op_hv(kind, X, Y)
    acc = {c: ({}, {}) for c in CLASSES}
    for n in ns:
        st = one_loop_structures(W, 4 + n, gluon_dim)
        for c in CLASSES:
            M0, M2 = hv_parts(st[c])
            acc[c][0][n] = M0; acc[c][1][n] = M2
    out = {}
    for c in CLASSES:
        x = interp_dicts(acc[c][0]); y = interp_dicts(acc[c][1])
        out[c] = (decompose4(x) if x else {}, decompose4(y) if y else {})
    return out


def hv_phys(xy, tauval=tau):
    x, y = xy
    out = {k: v for k, v in x.items()}
    for k, v in y.items():
        out[k] = sp.expand(out.get(k, 0) - (1 - tauval) * nsym / 2 * v)
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


# ---- NDR -----------------------------------------------------------------------------------------
NS_NDR = (2, 4, 6, 8)


def bk_coeffs(t, D, kmax=6):
    """t = sum_k c_k B_k,  B_k = sum_{|S|=k} e_S (x) e_S.  Returns {k: c_k}; checks O(D) invariance on
    a second blade of the same grade and that no off-diagonal entries exist."""
    assert all(S == T for S, T in t), "not O(D) invariant"
    out = {}
    for (S, _), v in t.items():
        k = bin(S).count('1')
        if k in out:
            assert out[k] == v, "not O(D) invariant"
        out[k] = v
    # completeness: every blade of an occurring grade must be present
    for k in out:
        cnt = sum(1 for (S, _) in t if bin(S).count('1') == k)
        assert cnt == sp.binomial(D, k), (k, cnt)
    return out


def ndr_one_loop(kind, ns=NS_NDR, pre=None):
    """{class: {k: c_k(n)}} for the gamma5-free operator (S, V or T with d-dim indices).
    pre: optional function D -> tensor, to insert an arbitrary gamma5-free structure."""
    acc = {c: {} for c in CLASSES}
    for n in ns:
        D = 4 + n
        W = pre(D) if pre else op_ndr(kind, D)
        st = one_loop_structures(W, D)
        for c in CLASSES:
            acc[c][n] = bk_coeffs(st[c], D)
    return {c: interp_dicts(acc[c]) for c in CLASSES}


def ndr_rules(scheme):
    """Prescription: B_k P_X (x) P_Y  ->  physical structures (+ evanescent), n = -2 eps.
    Four-dimensional parts:  B_0 = S, B_1 = V, B_2 = -T/2 (=0 for X != Y), B_3 = +-V, B_4 = +-S.
    O(eps) parts are the scheme:
      'BMU'  : fixed by the Greek identities of Buras-Misiak-Urban as listed in Aebischer-Pesut
               2208.10513 App. 'Generalised Greek Identities' at a_i=b_i=...=1 (derived in k1_validate.py):
                 LL: B_3 -> (1 + eps/3) V ;  B_4 -> (1 + u eps) S + v eps T   (u, v from the TLL identities)
                 LR: B_3 -> (-1 + 5 eps/3) V ;  B_2 -> 3 eps S
      'AS'   : antisymmetrized basis with 4D duality, no O(eps) terms (the B_k with k>=5 and the
               differences B_k - [4D value] are the evanescent structures)."""
    e = eps
    if scheme == 'BMU':
        return {'same': {0: {'S': 1}, 1: {'V': 1}, 2: {'T': -sp.Rational(1, 2)},
                         3: {'V': 1 + e / 3}, 4: {'S': 1 + BMU_U * e, 'T': BMU_V * e}},
                'opp': {0: {'S': 1}, 1: {'V': 1}, 2: {'S': 3 * e}, 3: {'V': -1 + 5 * e / 3}, 4: {'S': -1}}}
    if scheme == 'AS':
        return {'same': {0: {'S': 1}, 1: {'V': 1}, 2: {'T': -sp.Rational(1, 2)}, 3: {'V': 1}, 4: {'S': 1}},
                'opp': {0: {'S': 1}, 1: {'V': 1}, 2: {}, 3: {'V': -1}, 4: {'S': -1}}}
    raise ValueError


BMU_U = sp.Rational(-13, 6)     # set/verified in k1_validate.py (solved from the two TLL Greek identities)
BMU_V = sp.Rational(-1, 6)


def ndr_phys(ck, X, Y, scheme):
    """apply the prescription to {k: c_k(n)}; returns {name: series in eps to O(eps)}."""
    rules = ndr_rules(scheme)['same' if X == Y else 'opp']
    out = {}
    for k, c in ck.items():
        c = sp.expand(c.subs(nsym, -2 * eps))
        if k not in rules:
            assert sp.expand(c.subs(eps, 0)) == 0 or k >= 5, (k, c)
            continue
        for nm, f in rules[k].items():
            name = nm + X + Y
            out[name] = out.get(name, 0) + c * f
    return {k: sp.series(sp.expand(v), eps, 0, 2).removeO() for k, v in out.items() if sp.expand(v) != 0}


def eps_parts(d):
    """{name: poly in n or eps} -> ({name: c0}, {name: c1}) with n = -2 eps."""
    c0, c1 = {}, {}
    for k, v in d.items():
        v = sp.expand(sp.expand(v).subs(nsym, -2 * eps))
        a0 = v.coeff(eps, 0); a1 = v.coeff(eps, 1)
        if a0 != 0: c0[k] = a0
        if a1 != 0: c1[k] = a1
    return c0, c1


# ---- colour assembly -----------------------------------------------------------------------------
def assemble(per_class):
    """per_class: {class: {name: coefficient}} (either the eps^0 or the eps^1 coefficients).
    Returns the 2x2-colour result  {('O'|'Ot'): {(name, 'O'|'Ot'): coeff}}  of  sum colour*s*c/4,
    i.e. the coefficient multiplying a_s (times 1/eps for c0, times 1 for c1)."""
    res = {'O': {}, 'Ot': {}}

    def add(src, name, col, val):
        d = res[src]
        d[(name, col)] = sp.simplify(d.get((name, col), 0) + val)
    for c in CLASSES:
        s = SIGN[c]
        for name, v in per_class[c].items():
            v = sp.Rational(1, 4) * s * v
            if c in ('a1', 'a2'):
                add('O', name, 'O', CF * v)
            else:
                add('O', name, 'Ot', v / 2); add('O', name, 'O', -v / (2 * Nc))
            if c in ('c1', 'c2'):
                add('Ot', name, 'Ot', CF * v)
            else:
                add('Ot', name, 'O', v / 2); add('Ot', name, 'Ot', -v / (2 * Nc))
    return {k: {kk: sp.factor(vv) for kk, vv in d.items() if sp.simplify(vv) != 0} for k, d in res.items()}
