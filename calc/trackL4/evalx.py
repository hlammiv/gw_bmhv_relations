"""Track L4: evaluation of diagram lists (projection, integration, colour) for the three function types:
  'SE'  fermion self-energy, ratio to i pslash:      Tr[pslash Gamma]/4  (p^2 = 1)
  'V'   psibar(p) G^a_mu(0) psi(p), ratio to i gamma^mu T^a: A (gamma^mu) and B (p^mu pslash) from
        P1 = Tr[gamma_mu Gamma^mu], P2 = p_mu Tr[pslash Gamma^mu]; BMHV: A = (P1-P2)/12, B = (4P2-P1)/12,
        NDR: A = (P1-P2)/(4(d-1)), B = P2/4 - A
  'RC'  Rbar(-p) c^b(0) psi(p), ratio to the tree vertex (scalar part of the P_R structure): Tr[Gamma]/4."""
import sympy as sp
from flint import fmpq as Q
from feyn import A, Pv, sE, colour_coeffs, BASIS, I, new_idx, run_series

_colcache = {}


def tyy(sc):
    return 4 if sc == 'B' else 'D'


def numerators(d, kind, sc, mu=None):
    t = tyy(sc)
    el = d.line_elems()
    lor = d.lorentz()
    if kind == 'SE':
        return [[A.smul(A.trace([Pv] + el, t), Q(1, 4))] + lor]
    if kind == 'RC':
        return [[A.smul(A.trace(el, t), Q(1, 4))] + lor]
    p1 = [A.trace([mu] + el, t)] + lor
    p2 = [A.trace([Pv] + el, t), A.pair(t, mu, Pv)] + lor
    return [p1, p2]


def project(kind, sc, vals):
    if kind != 'V':
        return vals[0], None
    P1, P2 = vals
    if sc == 'B':
        a, b = (P1 - P2) / 12, (4 * P2 - P1) / 12
    else:
        d = 4 - 2 * sE
        a = (P1 - P2) / (4 * (d - 1))
        b = P2 / 4 - a
    tr = lambda x: sp.expand(sp.series(sp.expand(x), sE, 0, 1).removeO())
    return tr(a), tr(b)


def evaluate(diags, kind, sc, ext, mu=None, deg=2, verbose=True):
    """returns dict basis -> (A, B) series (B None unless kind == 'V'), and per-diagram dict"""
    tot = {}
    per = {}
    for d in diags:
        nums = numerators(d, kind, sc, mu)
        ser = [run_series(n, d) for n in nums]       # list over numerators of list over ct terms (cs, series)
        for k in range(len(d.ct)):
            cs = ser[0][k][0]
            key = (d.name, cs)
            if key not in _colcache:
                _colcache[key] = colour_coeffs(d, ext, cs, deg)
            col = _colcache[key]
            a, b = project(kind, sc, [s[k][1] for s in ser])
            for bname, c in zip(BASIS[deg], col):
                if c == 0:
                    continue
                w = sp.expand(c * d.fac)
                assert sp.im(w) == 0, (d.name, w)
                aa = sp.expand(w * a)
                bb = sp.expand(w * b) if b is not None else 0
                t0 = tot.get(bname, (0, 0))
                tot[bname] = (sp.expand(t0[0] + aa), sp.expand(t0[1] + bb))
                p0 = per.get((d.name, bname), (0, 0))
                per[(d.name, bname)] = (sp.expand(p0[0] + aa), sp.expand(p0[1] + bb))
    return tot, per
