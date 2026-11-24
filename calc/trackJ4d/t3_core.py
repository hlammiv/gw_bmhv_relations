"""Track J4d: shared physics pieces built on t3_lib (bubble, photon counterterms, diagram skeletons, lemma)."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t3_lib import *

T0 = time.time()
def say(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ photon pieces inside a Diagram
def add_bubble(D, a, b, K, mname, line):
    """i Pi^{ab}(K): closed right-handed loop on trace line `line`, loop momentum mname:
    (-1/2) tr4[gbar^a S(m) gbar^b S(m+K)] times the loop factor i."""
    B = D.B
    m = B.e(B.idx(mname))
    mK = tuple(x + y for x, y in zip(m, K))
    D.vertex(line, a).prop(line, m).vertex(line, b).prop(line, mK)
    D.factor(sp.Rational(-1, 2)*I)
    return D


def add_ct(D, a, b, K, cv):
    """photon counterterm tensor i Pi_ct^{ab}(K) = cg Kb^2 g + ck Kb^a Kb^b + ch Khat^2 g,
    Khat^2 = K^2 - Kb^2 = -(-K^2) - Kb^2.  cv = (cg, ck, ch) (numbers or LS)."""
    B = D.B
    cg, ck, ch = [c if isinstance(c, LS) else LS.const(c) for c in cv]
    kk = fdot(B, K, K)
    opts = [(cg - ch, None, 'd_(%s,%s)*%s' % (a, b, kk), []),
            (ck, None, fvec(B, K, a) + '*' + fvec(B, K, b), []),
            (-ch, None, 'd_(%s,%s)' % (a, b), [(K, -1, 0)])]
    return D._app(opts)


def photon_chain(D, a_in, a_out, K, xi_, pieces, mnames, cvals, line0=2, tagidx=9):
    """dressed photon from a_in to a_out with momentum K: D X1 D X2 D ..., pieces: 'b' (bubble) or 'c'
    (counterterm tensor with values cvals)."""
    idx = [a_in]
    for i in range(len(pieces)):
        idx += ['a%d%d' % (tagidx, 2*i), 'a%d%d' % (tagidx, 2*i + 1)]
    idx.append(a_out)
    D.photon(idx[0], idx[1], K, xi_)
    mi = 0
    for i, pc in enumerate(pieces):
        a, b = idx[1 + 2*i], idx[2 + 2*i]
        if pc == 'b':
            add_bubble(D, a, b, K, mnames[mi], line0 + mi); mi += 1
        else:
            add_ct(D, a, b, K, cvals)
        D.photon(b, idx[3 + 2*i], K, xi_)
    return D


# ------------------------------------------------------------------ the one-loop photon counterterms
def photon_counterterms():
    """-K[i Pi] (MS pole at d-dim K, evanescent part included) and the finite 4D non-transverse restoring term,
    generated from the bubble itself.  Returns (cg, ck, ch) as LS and an info dict (sympy)."""
    B = Basis(['m', 'w'])
    K = B.e(1)
    ell = sp.Symbol('ellK')
    res = {}
    for nm, close in (('C1', 'd_(a1,a2)'), ('C2', 'w(a1)*w(a2)')):
        D = Diagram(B)
        add_bubble(D, 'a1', 'a2', K, 'm', 1)
        D.raw(None, close)
        T = integrate(D.terms(tag='bub'), B, 'm')
        dd = {}
        iw = B.pi(1, 1)
        for (eg, gk, dens), num in T.items():
            (M, n, j), = dens
            for mono, c in num.items():
                dd[(mono[iw], n)] = expand_ls(c, eg, gk, [(j, ell)], 1)
        res[nm] = dd
    c1, c2 = res['C1'], res['C2']
    assert set(c1) <= {(1, 0), (0, -1)} and set(c2) <= {(2, 0), (1, -1)}, (c1.keys(), c2.keys())
    u1 = c1.get((1, 0), 0); u2 = c1.get((0, -1), 0); v1 = c2.get((2, 0), 0); v2 = c2.get((1, -1), 0)
    # C1 = u1 D + u2 X, C2 = v1 D^2 + v2 D X (times (-K^2)^{-ep}); tensor A g + Bt Kb Kb, A = al1 D + al2 X
    al2 = v2; al1 = sp.expand((u1 - v1)/3); be = sp.expand((4*v1 - u1)/3)
    assert sp.expand(u2 - 4*v2) == 0
    for e in (al1, al2, be):
        assert not pole_part(e).has(ell)
    # -K: -(pole(al1) D g + pole(al2) X g + pole(be) Kb Kb), X = -Kb^2 - Kh^2
    cg_s = -(pole_part(al1) - pole_part(al2)); ch_s = pole_part(al2); ck_s = -pole_part(be)
    nt = sp.expand(al1 - al2 + be)                   # non-transverse 4D coefficient
    assert pole_part(nt) == 0, nt
    ntf = nt.coeff(ep, 0)
    assert not ntf.has(ell), ntf
    cg_f = -ntf
    cv = (LS.from_sympy(cg_s + cg_f), LS.from_sympy(ck_s), LS.from_sympy(ch_s))
    info = dict(cg_s=cg_s, cg_f=cg_f, ck_s=ck_s, ch_s=ch_s)
    return cv, info


# ------------------------------------------------------------------ x, y from P1, P2; lemma
def proj_xy(v1, v2):
    return sp.expand((4*v1 - v2)/3), sp.expand(4*(v2 - v1)/3)


def cj_add(cj, key, c, extra=None):
    cj.setdefault(key, []).append((c, extra))


def outer_to_cj(cj, T, B, qname, extra=None):
    for key, c in outer4(T, B, qname).items():
        cj_add(cj, key, c, extra)
    return cj


def lemma(cj, order=0, weights='rule'):
    """cj: dict (j, eg, gk) -> list of (LS, extra sympy factor or None).  Returns
    e^{ep gE}/Gamma(1-ep) sum_j -w_j c_j, w_j = 1/(1+j) (rule) or 1 (literal), expanded to ep^order."""
    tot = 0
    for (j, eg, gk), lst in cj.items():
        w = sp.Rational(1, 1 + j) if weights == 'rule' else 1
        gk2 = merge_gk(gk, ((-1, -1),))
        for c, extra in lst:
            tot += expand_ls(c*qq(-w), eg + 1, gk2, [], order, extra)
    return sp.expand(tot)


def cj_values(cj, order=0):
    """the c_j themselves (with their Gamma factors and e^{ep gE} expanded), summed per j."""
    out = defaultdict(int)
    for (j, eg, gk), lst in cj.items():
        for c, extra in lst:
            out[j] += expand_ls(c, eg, gk, [], order, extra)
    return {j: sp.expand(v) for j, v in out.items()}


def nice(e, lo=-4, hi=0):
    return ser_str(zred(e), lo, hi)


def interp_xi(vals, deg=None):
    """vals: dict xi_value -> sympy expr; Lagrange interpolation in xi (exact)."""
    pts = sorted(vals)
    x = sp.Symbol('xi')
    tot = 0
    for i, xi_i in enumerate(pts):
        li = 1
        for j, xj in enumerate(pts):
            if j != i: li *= (x - xj)/sp.Integer(xi_i - xj)
        tot += vals[xi_i]*li
    return sp.expand(tot)
