"""Track J4f: groups (Gamma, site) of the restricted forest rule R_j, counterterm values, rule and direct
evaluation on top of fpipe (FORM + Forcer), with general xi (gx = 1 - xi symbolic)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fpipe import *
from fpipe import _LOC

KV = {}            # blob key -> c_pole (unit item coefficients); vertex blobs: x-part
KVFILE = os.path.join(CACHE, 'kvals_v3%s.json' % ('_xi1' if XI1 else ''))
if os.path.exists(KVFILE):
    KV.update({k: sp.sympify(v, locals=_LOC) for k, v in json.load(open(KVFILE)).items()})
SYMV = {}          # item-coefficient symbols -> values (sympy in ep, gx)


def save_kv():
    json.dump({k: str(v) for k, v in KV.items()}, open(KVFILE, 'w'))


def pole(e):
    e = sp.expand(e)
    return sp.expand(sum(e.coeff(ep, k)*ep**k for k in range(-6, 0)))


def unit(T):
    return Term(T.items, T.photons, T.site, 1, T.name)


def kval(bl, log=None):
    """c_pole of the R-bar subtracted blob (unit item coefficients).  SE blob B = i c pbar-slash;
    vertex blob at zero photon momentum B = i (c gbar + d pbar pbar-slash/pbar^2): c (d must have no pole)."""
    k = bl.key()
    if k in KV: return KV[k]
    bl = unit(bl)
    isv = any(x[0] == 'JV' for x in bl.items)
    subs = subgraphs(bl, avoid_site=False, proper=True)
    for sg in subs: kval(blob(bl, sg), log)
    totc = 0; totd = 0
    for M in disjoint_sets(subs):
        Tm = contract(bl, M, KV)
        L = len(Tm.photons)
        kp = npole(Tm.coef)
        if isv:
            r, nin = run_term(Tm, 'direct', ['P1', 'P2'], L + 1 + kp)
            x_, y_ = direct_xy(r, L, order=kp)
            totc += Tm.coef*x_; totd += Tm.coef*y_
        else:
            r, nin = run_term(Tm, 'direct', ['SE'], L + 1 + kp)
            f = sp.expand(sp.series(sp.exp(-L*ep*Lp), ep, 0, 8).removeO())
            totc += Tm.coef*ser(r['SE']*f, kp)
    c = pole(totc)
    if c.has(Lp): raise ValueError('non-local counterterm for %s: %s' % (k, c))
    if isv and pole(totd) != 0: raise ValueError('pole in the pbar pbar-slash structure of %s: %s' % (k, pole(totd)))
    KV[k] = c; save_kv()
    if log: log('  K-value %s: c_pole = %s' % (k, nice(subs_xi(c))))
    return c


def forest_terms(T):
    subs = subgraphs(T, avoid_site=True, proper=True)
    for sg in subs: kval(blob(T, sg))
    return [contract(T, M, KV) for M in disjoint_sets(subs)]


def val(e):
    return sp.expand(sp.sympify(e).subs(SYMV))


def npole(cf):
    """order of the leading pole of a coefficient (0 if none)."""
    cf = sp.expand(cf)
    if cf == 0 or not cf.has(ep): return 0
    lo = min(sp.Poly(sp.expand(cf*ep**12), ep).monoms())[0] - 12
    return max(0, -lo)


SOFT_ORDER = 3


def group_rule(T, info=None):
    """rule value of the group (T, site): hard region (p = 0) of every forest term plus the factorised leading
    soft regions.  Returns dict(x, y, cj_hard {j: c}, cj_soft_x, soft list)."""
    cjh = defaultdict(int); cjsx = defaultdict(int); cjsy = defaultdict(int); softs = []
    for Tm in forest_terms(T):
        cf = val(Tm.coef)
        if cf == 0: continue
        k = npole(cf)
        r = run_term(Tm, 'rule', ['P1'], (len(Tm.photons) - 1 + k) if len(Tm.photons) > 1 else 0)
        if r is not None:
            res, nin = r
            cjh[nin] += cf*rule_cj(res['P1'], nin, k)
        for (a, b) in soft_regions(Tm):
            H = hard_part(Tm, a, b); S = soft_part(Tm, a, b)
            rh = run_term(H, 'rule', ['P1'], (len(H.photons) - 1 + SOFT_ORDER + k) if len(H.photons) > 1 else 0)
            if rh is None: continue
            resh, ninh = rh
            h = ser(I*rule_cj(resh['P1'], ninh, SOFT_ORDER + k), SOFT_ORDER + k)
            LS = len(S.photons)
            rs, _ = run_term(S, 'direct', ['P1', 'P2'], LS + SOFT_ORDER + k)
            xs, ys = direct_xy(rs, LS, order=SOFT_ORDER + k)
            cjsx[ninh] += ser(cf*h*xs, 0); cjsy[ninh] += ser(cf*h*ys, 0)
            softs.append((Tm.key(), (a, b), ninh))
    cjh = {j: ser(v, 0) for j, v in cjh.items()}
    x = lemma(cjh) + lemma(dict(cjsx)); y = lemma(dict(cjsy))
    xl = lemma(cjh, weights='literal') + lemma(dict(cjsx), weights='literal')
    return dict(x=sp.expand(x), y=sp.expand(y), xlit=sp.expand(xl), cjh=cjh, cjsx=dict(cjsx), cjsy=dict(cjsy),
                softs=softs)


def group_direct(T, order=0):
    """direct d-dim value at p of the group: the term and its forest terms (or a no-site term with its forests)."""
    X = 0; Y = 0
    for Tm in forest_terms(T):
        cf = val(Tm.coef)
        if cf == 0: continue
        L = len(Tm.photons)
        k = npole(cf)
        r, _ = run_term(Tm, 'direct', ['P1', 'P2'], L + order + k)
        x_, y_ = direct_xy(r, L, order + k)
        X += cf*x_; Y += cf*y_
    return sp.expand(X), sp.expand(Y)


def finiteness(res):
    """(H2) at large s: sum_j c_j s^{-j ep} (soft terms with their L) must be pole-free for every ln s."""
    ls = sp.Symbol('ls')
    tot = 0
    for d in (res['cjh'], res['cjsx']):
        for j, c in d.items():
            tot += c*sp.series(sp.exp(-j*ep*ls), ep, 0, 5).removeO()
    tot = ser(sp.expand(tot), -1)
    return sp.expand(tot)
