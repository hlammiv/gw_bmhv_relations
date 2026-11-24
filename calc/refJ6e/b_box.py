# Referee J6e (b): W-gamma box at zero external momenta, dimensional IR, BMHV(c_gamma, tau) - NDR(a)
# per diagram, Feynman W, general xi_A.  Own engine (eng.py), own projections:
#  HV : 4-dim parts reduced exactly (trace projection onto gbar P_L (x) gbar P_L);
#       sum ghat^a ghat^b G (x) ghat_a ghat_b G' -> tau nh G(x)G' ; reversed order -> (2 - tau) nh ;
#       one ghat per line -> 0 (Track K convention, trackK.tex l.58/78-79).
#  NDR: exact D-dim reduction onto B1, B3 ; B3 -> (1 - (1 + 4a/3) eps) V  (E18 / worker note) ,
#       D = 4 - 2 eps.
# Normalization: M_box/M_tree = Q_i Q_j (alpha/4pi) * c(D) * (-1/eps + ...), c includes s1 s2.
import itertools
import numpy as np
import sympy as sp
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eng import *

c, xi, tau, a = sp.symbols('c_gamma xi_A tau a')
eps = sp.Symbol('eps')
PLR = np.eye(4) / 2 + G5 / 2   # P_R
HALF = sp.Rational(1, 2)
PL_terms = [(HALF, []), (-HALF, [('5',)])]

def cLL(M1, M2):
    s = 0
    for nu in range(4):
        s += ETA[nu] * np.trace(M1 @ G[nu] @ PLR) * np.trace(M2 @ G[nu] @ PLR)
    return s / 16

def bar_pair(b1, b2):
    """sum over all bar labels of both lines; return LL coefficient"""
    labs = []
    for t in b1 + b2:
        if t[0] == 'b' and t[1] not in labs:
            labs.append(t[1])
    tot = 0
    for vals in itertools.product(range(4), repeat=len(labs)):
        asg = dict(zip(labs, vals))
        w = 1
        for l in labs:
            w *= ETA[asg[l]]
        M1 = ONE4
        for t in b1:
            M1 = M1 @ (t[1] if t[0] == 'B' else G[asg[t[1]]])
        M2 = ONE4
        for t in b2:
            M2 = M2 @ (t[1] if t[0] == 'B' else G[asg[t[1]]])
        tot += w * cLL(M1, M2)
    return tot

def hat_pattern(h1, h2):
    l1 = [t[1] for t in h1]; l2 = [t[1] for t in h2]
    if not l1 and not l2:
        return sp.Integer(1)
    if len(l1) == 1 and len(l2) == 1:
        assert l1 == l2
        return sp.Integer(0)
    if len(l1) == 2 and len(l2) == 2:
        if l1 == l2:
            return tau * nh
        if l1 == l2[::-1]:
            return (2 - tau) * nh
    raise ValueError((l1, l2))

# templates: tokens 'PH' photon vertex, 'K' fermion kslash, 'W' W vertex, 'PL'
TPL = {'b': (['PH', 'K', 'W', 'PL'], ['PH', 'K', 'W', 'PL'], -1),
       'c2': (['W', 'PL', 'K', 'PH'], ['PH', 'K', 'W', 'PL'], +1),
       'c1': (['PH', 'K', 'W', 'PL'], ['W', 'PL', 'K', 'PH'], +1),
       'bp': (['W', 'PL', 'K', 'PH'], ['W', 'PL', 'K', 'PH'], -1)}

def bmhv(diag, part):
    """part 'F' (g_ab of photon) or 'X' (-(1-xi) k_a k_b / k^2 piece). returns c(D) (projected, incl. tensor factor)"""
    t1, t2, s12 = TPL[diag]
    total = sp.Integer(0)
    # photon options
    if part == 'F':
        phot = [(sp.Integer(1), ('b', 'A'), ('b', 'A'), []), (c**2, ('h', 'A'), ('h', 'A'), [])]
    else:
        # each photon vertex -> slot: full (coef 1) or hat-only (coef -(1-c))
        phot = []
        for (w1, k1) in ((1, ('g', 1, 1)), (-(1 - c), ('g', 1, 0))):
            for (w2, k2) in ((1, ('g', 1, 1)), (-(1 - c), ('g', 1, 0))):
                phot.append((-(1 - xi) * w1 * w2, ('S', 'p1'), ('S', 'p2'), [('p1', k1), ('p2', k2)]))
    for (wp, A1, A2, extra) in phot:
        slots = {'k1': ('g', 1, 1), 'k2': ('g', 1, 1)}
        for sid, kd in extra:
            slots[sid] = kd
        r, tf = tensor_factor(len(slots))
        for (cp1, p1) in PL_terms:
            for (cp2, p2) in PL_terms:
                def mk(tpl, Atok, ks, pt):
                    out = []
                    for x in tpl:
                        if x == 'PH': out.append(Atok)
                        elif x == 'K': out.append(('S', ks))
                        elif x == 'W': out.append(('b', 'W'))
                        elif x == 'PL': out += pt
                    return out
                L1 = mk(t1, A1, 'k1', p1); L2 = mk(t2, A2, 'k2', p2)
                for cc, asg in tensor_reduce(slots):
                    l1 = [asg[x[1]] if x[0] == 'S' else x for x in L1]
                    l2 = [asg[x[1]] if x[0] == 'S' else x for x in L2]
                    sg1, b1, h1, s51 = normal(l1, 'BMHV')
                    sg2, b2, h2, s52 = normal(l2, 'BMHV')
                    for hc1, r1 in reduce_hats(h1):
                        for hc2, r2 in reduce_hats(h2):
                            hp = hat_pattern(r1, r2)
                            if hp == 0:
                                continue
                            bb1 = b1 + ([('B', G5)] if s51 else [])
                            bb2 = b2 + ([('B', G5)] if s52 else [])
                            # bar_pair uses 'B' tokens as fixed matrices (G5 appended at right end)
                            val = bar_pair(bb1, bb2)
                            if abs(val) < 1e-12:
                                continue
                            total += wp * cp1 * cp2 * cc * sg1 * sg2 * hc1 * hc2 * hp * tosym(val)
        total = total  # tensor factor applied below per part (same r for all photon options)
    return sp.expand(s12 * total * tf)

# ---------------- NDR: D-dim strings
def ndr_reduce_line(lst):
    """within-line contraction of D-dim gammas; returns list of (coef, remaining labels)"""
    res = {}
    _nred(tuple(lst), sp.Integer(1), res)
    return [(v, list(k)) for k, v in res.items() if v != 0]

def _nred(h, cf, res):
    pos = {}; first = None
    for j, l in enumerate(h):
        if l in pos:
            first = (pos[l], j); break
        pos[l] = j
    if first is None:
        res[h] = res.get(h, 0) + cf; return
    i, j = first; L = h[i]
    if j == i + 1:
        _nred(h[:i] + h[j + 1:], cf * Dsym, res); return
    x = h[j - 1]
    _nred(h[:j - 1] + (L, x) + h[j + 1:], -cf, res)
    rest = list(h[:j - 1] + h[j + 1:]); rest[i] = x
    _nred(tuple(rest), 2 * cf, res)

def gterms(l):
    a, b, cc = l
    return [(1, frozenset((a, b)), cc), (-1, frozenset((a, cc)), b), (1, frozenset((b, cc)), a)]

def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s

def ndr_pair(l1, l2):
    """-> (B1 coef, B3 coef) for fully cross-contracted strings"""
    if len(l1) == 1:
        assert l1 == l2
        return (sp.Integer(1), sp.Integer(0))
    assert len(l1) == 3 and sorted(l1) == sorted(l2)
    perm = [l1.index(x) for x in l2]
    b3 = 6 * perm_sign(perm)
    b1 = 0
    for s1, p1, r1 in gterms(l1):
        for s2, p2, r2 in gterms(l2):
            b1 += s1 * s2 * (Dsym if p1 == p2 else 1)
    return (sp.sympify(b1), sp.sympify(b3))

def ndr(diag, part):
    t1, t2, s12 = TPL[diag]
    total = sp.Integer(0)
    if part == 'F':
        L1t = [x for x in t1 if x != 'PL']; L2t = [x for x in t2 if x != 'PL']
        slots = ['k1', 'k2']; wp = sp.Integer(1)
    else:
        L1t = [x for x in t1 if x != 'PL']; L2t = [x for x in t2 if x != 'PL']
        slots = ['k1', 'k2', 'p1', 'p2']; wp = -(1 - xi)
    r, tf = tensor_factor(len(slots))
    # (in NDR P_L moves to the right end with sign +1: an even number of gammas follows it here)
    for m in matchings(slots):
        lab = {}
        for (x, y) in m:
            lab[x] = lab[y] = 'L' + x + y
        def mk(tpl, ks, ps):
            out = []
            for x in tpl:
                if x == 'PH': out.append('A' if part == 'F' else lab[ps])
                elif x == 'K': out.append(lab[ks])
                elif x == 'W': out.append('W')
            return out
        l1 = mk(L1t, 'k1', 'p1'); l2 = mk(L2t, 'k2', 'p2')
        for c1, r1 in ndr_reduce_line(l1):
            for c2, r2 in ndr_reduce_line(l2):
                B1, B3 = ndr_pair(r1, r2)
                total += wp * c1 * c2 * (B1 + B3 * (1 - (1 + 4 * a / 3) * eps))
    return sp.expand(s12 * total * tf)

def check_parity_moves():
    for d in TPL:
        for tpl in TPL[d][:2]:
            i = tpl.index('PL')
            assert sum(1 for x in tpl[i + 1:] if x in ('K', 'PH', 'W')) % 2 == 0

if __name__ == '__main__':
    check_parity_moves()
    import pickle
    res = {}
    for d in ['b', 'c2', 'c1', 'bp']:
        tot = 0
        for part in ['F', 'X']:
            cb = bmhv(d, part).subs(nh, Dsym - 4)
            cn = ndr(d, part)
            cb = sp.expand(cb.subs(Dsym, 4 - 2 * eps)); cn = sp.expand(cn.subs(Dsym, 4 - 2 * eps))
            diff = sp.simplify(cb - cn)
            d0 = sp.simplify(diff.subs(eps, 0))
            hard = sp.factor(sp.limit(-diff / eps, eps, 0))
            print(d, part, ' BMHV(D=4)=', sp.simplify(cb.subs(eps, 0)), ' NDR(D=4)=', sp.simplify(cn.subs(eps, 0)),
                  ' diff(D=4)=', d0, '  hard =', hard, flush=True)
            tot += hard
            res[(d, part)] = hard
        print('  ', d, 'total hard =', sp.factor(sp.expand(tot)), ' ; at c=1:', sp.expand(tot.subs(c, 1)))
    pickle.dump(res, open('b_box.pkl', 'wb'))
