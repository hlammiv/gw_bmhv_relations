"""SC4 driver.  python3 -I run.py <func> <kin> <scheme> <cls> [scan]
func: S (psibar psi), V (psibar G psi), R (Rbar c psi), G (cbar c), and for the one-loop counterterm checks GG, GGG, CGC;
kin: V: 1 = psibar(p) G(0) psi(p), 2 = psibar(p) G(p) psi(0);  R: 1 = c(0) psi(p), 2 = c(p) psi(0);  others 1.
scheme: B (BMHV, p = pbar + phat, O(eta)) or N (NDR);  cls: P (pure-gauge colours) or S (S2 colours).
Writes res_<tag>.pkl  {'one': {key: expr}, 'two': {key: expr}, 'diag': [(label, order, {key: expr})]}
keys: S, R: f0, f1 (f = f0 + eta f1);  G: X, Y (Pi = X (1-eta) + Y eta);  V: A0, A1, B0, B1, C0.
Ratios to the tree, units a^order, two-loop order = two-loop graphs + one-loop graphs with one one-loop counterterm.
L = ln(p^2/mu^2) restored by (p^2)^(-n ep) per n-loop integral."""
import sys, os, pickle, time, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import feyn

ep, xi, Ls, C2, CA, S2, epi, cC2, cCA, cS2, lam = sp.symbols('ep xi L C2 CA S2 epi cC2 cCA cS2 lam')
P_ = {'p': 1}
M_ = {'p': -1}
Z_ = {}


def externals(func, kin):
    if func == 'S':
        return ['eo', 'ei'], {'eo': M_, 'ei': P_}
    if func == 'G':
        return ['co', 'ci'], {'co': M_, 'ci': P_}
    if func == 'R':
        if kin == 1:
            return ['eR', 'ci', 'ei'], {'eR': M_, 'ci': Z_, 'ei': P_}
        return ['eR', 'ci', 'ei'], {'eR': M_, 'ci': P_, 'ei': Z_}
    if func == 'V':
        if kin == 1:
            return ['eo', 'ei', 'eg'], {'eo': M_, 'ei': P_, 'eg': Z_}
        return ['eo', 'ei', 'eg'], {'eo': M_, 'ei': Z_, 'eg': P_}
    if func == 'GG':
        return ['eg', 'eh'], {'eg': P_, 'eh': M_}
    if func == 'GGG':
        return ['eg', 'eh', 'ek'], {'eg': P_, 'eh': M_, 'ek': Z_}
    if func == 'CGC':      # cbar(p) G(p) c(0)
        return ['co', 'ci', 'eg'], {'co': M_, 'ci': Z_, 'eg': P_}
    raise ValueError(func)


def projectors(func, B, bm):
    """FORM projector strings (multiplied from the left onto line*pref)"""
    J = 'zJ%d' % (B.maxJ + 1)
    ie = B.iext
    if func == 'V':
        if bm:
            return {'P1': '(1/i_)*(1/4)*FG(%s)*BP(%s,%s)' % (J, J, ie), 'P2': '(1/i_)*(1/4)*FG(PB)*p(%s)' % ie,
                    'P3': '(1/i_)*(1/4)*FG(PB)*hp(%s)' % ie}
        return {'P1': '(1/i_)*(1/4)*FG(%s)' % ie, 'P2': '(1/i_)*(1/4)*FG(p)*p(%s)' % ie}
    if func == 'S':
        return {'P1': '(1/(-i_))*(1/4)*FG(%s)' % ('PB' if bm else 'p')}
    if func == 'R':
        return {'P1': '(1/(-i_))*(1/4)'}
    if func == 'G':
        return {'P1': '(-1)'}
    if func == 'GG':      # external gluon indices: iX (eg end), iY (eh end)
        a, b = B.iext_pair
        out = {'Q1': 'd_(%s,%s)' % (a, b), 'Q2': 'p(%s)*p(%s)' % (a, b)}
        if bm:
            out.update({'Q3': 'hp(%s)*hp(%s)' % (a, b), 'Q4': 'p(%s)*hp(%s)' % (a, b)})
        return out
    if func == 'GGG':     # contract with W = 2 d(X,Y) p_Z - d(Y,Z) p_X - d(Z,X) p_Y (tree at (p,-p,0) is i f W)
        a, b, c = B.iext_trip
        return {'W': '(1/i_)*(2*d_(%s,%s)*p(%s)-d_(%s,%s)*p(%s)-d_(%s,%s)*p(%s))' % (a, b, c, b, c, a, c, a, b)}
    if func == 'CGC':     # tree i f p_mu
        return {'W': '(1/i_)*p(%s)' % B.iext}
    raise ValueError(func)


def laurent(x, nmax):
    x = sp.expand(x)
    return sp.Add(*[t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] <= nmax])


def graphs(func, kin, L, nct, cls):
    ext, em = externals(func, kin)
    return feyn.field_graphs(ext, L, nct, cls), em


def label(g):
    return '{%s} aut=%d ' % (','.join(sorted(g.type[v] for v in g.nodes)), g.aut) + ' '.join(
        '%s%s%s' % (t if t >= g.E else g.ext[t], {'g': '~', 'f': '>', 'c': ':', 's': '='}[k], h if h >= g.E else g.ext[h])
        for (t, h, k) in g.edges)


def evaluate(func, kin, scheme, L, nct, cls, tag, scan=False):
    bm = scheme == 'B'
    gs, em = graphs(func, kin, L, nct, cls)
    out = []
    order = L + nct
    for gi, g in enumerate(gs):
        B = feyn.build(g, em, L, bm, func)
        if B is None:
            continue
        B.func = func
        ext_names = g.ext
        if func == 'GG':
            B.iext_pair = tuple(_extidx(B, g, nm) for nm in ('eg', 'eh'))
        if func == 'GGG':
            B.iext_trip = tuple(_extidx(B, g, nm) for nm in ('eg', 'eh', 'ek'))
        terms = []
        if B.multi:
            for extra, lor in B.multi:
                terms.append((feyn.fit_colour(B, extra), lor))
        else:
            terms.append((feyn.fit_colour(B), '1'))
        prj = projectors(func, B, bm)
        exprs = []
        for ti, (cf, lor) in enumerate(terms):
            if all(c == 0 for _, c in cf):
                continue
            for pn, ps in prj.items():
                exprs.append(('t%d%s' % (ti, pn), '%s*%s*%s*%s' % (ps, B.line, B.pref, lor)))
        if not exprs:
            continue
        if scan:
            prog = feyn.form_program(exprs, B, bm, '%s_g%d.res' % (tag, gi), scan=True)
            txt = feyn.run_form_log(prog, '%s_g%d_scan' % (tag, gi))
            out.append(set(re.findall(r'HTN\((\d+),(\d+),(\d+),(\d+),(\d+)\)', txt)))
            continue
        prog = feyn.form_program(exprs, B, bm, '%s_g%d.res' % (tag, gi))
        t0 = time.time()
        res = feyn.parse(feyn.run_form(prog, '%s_g%d' % (tag, gi)))
        val = {}
        for ti, (cf, lor) in enumerate(terms):
            ce = sum(c * C2 ** b[0] * CA ** b[1] * S2 ** b[2] for b, c in cf)
            for pn in prj:
                nm = 't%d%s' % (ti, pn)
                if nm in res:
                    val[pn] = val.get(pn, 0) + ce * res[nm]
        w = sp.Rational(B.weight.numerator, B.weight.denominator)
        nmax = 2 - order
        for pn in list(val):
            v = sp.expand(w * val[pn])
            v = sp.expand(v.subs(epi, 1 / ep))
            v = laurent(v, nmax + 1)
            v = sp.expand(sum(laurent(v, nmax + 1 - k) * (-L * ep * Ls) ** k / sp.factorial(k) for k in range(5)))
            v = laurent(v, nmax)
            v = sp.expand(v.subs({cC2: C2, cCA: CA, cS2: S2}))
            assert sp.expand(v).coeff(lam, 1) == 0
            v = sp.expand(v)
            assert v.coeff(sp.I) == 0, ('imaginary part', label(g), v.coeff(sp.I))
            val[pn] = v
        out.append((label(g), order, val))
    return out


def _extidx(B, g, nm):
    for i, (t, h, k) in enumerate(g.edges):
        if k == 'g' and ((t < g.E and g.ext[t] == nm) or (h < g.E and g.ext[h] == nm)):
            return B.gix_ext[i]
    raise KeyError(nm)


def project(func, scheme, val, nmax):
    bm = scheme == 'B'
    if func == 'V':
        if bm:
            P = {k: (laurent(sp.expand(val.get(k, 0)).coeff(lam, 0), nmax), laurent(sp.expand(val.get(k, 0)).coeff(lam, 2), nmax))
                 for k in ('P1', 'P2', 'P3')}
            assert P['P3'][0] == 0
            A0 = sp.expand((P['P1'][0] - P['P2'][0]) / 3)
            B0 = sp.expand((4 * P['P2'][0] - P['P1'][0]) / 3)
            C0 = P['P3'][1]
            A1 = sp.expand((P['P1'][1] - P['P2'][1] - A0 - B0 + C0) / 3)
            B1 = sp.expand(P['P1'][1] - 4 * A1 + B0)
            return dict(A0=A0, A1=A1, B0=B0, B1=B1, C0=C0)
        P1, P2 = val.get('P1', 0), val.get('P2', 0)
        inv = sum(sp.Rational(1, 3) * (2 * ep / 3) ** k for k in range(8))       # 1/(d-1)
        A = laurent(sp.expand((P1 - P2) * inv), nmax)
        Bv = laurent(sp.expand(((4 - 2 * ep) * P2 - P1) * inv), nmax)
        return dict(A0=A, B0=Bv)
    if func in ('S', 'R', 'G'):
        v = sp.expand(val.get('P1', 0))
        v0, v2 = laurent(v.coeff(lam, 0), nmax), laurent(v.coeff(lam, 2), nmax)
        if not bm:
            assert v2 == 0
        if func == 'S':        # P1 = f (1 - eta)
            return dict(f0=v0, f1=sp.expand(v2 + v0))
        if func == 'R':
            return dict(f0=v0, f1=v2)
        return dict(X=v0, Y=sp.expand(v0 + v2))       # Pi = X (1-eta) + Y eta
    return {k: laurent(sp.expand(x), nmax) for k, x in val.items()}


def main():
    func, kin, scheme, cls = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    scan = len(sys.argv) > 5 and sys.argv[5] == 'scan'
    tag = '%s%d%s%s' % (func, kin, scheme, cls)
    if os.environ.get('SC4_NO_EV'):
        feyn.OPTS['no_ev'] = True
        tag += 'x'
    if os.environ.get('SC4_SW'):
        feyn.OPTS['sw'] = True
        tag += 'w'
    orders = [(1, 0), (2, 0), (1, 1)]
    if os.environ.get('SC4_ONELOOP'):
        orders = [(1, 0)]
    t0 = time.time()
    diag = []
    need = set()
    for L, nct in orders:
        if cls == 'S' and (L, nct) == (1, 0):
            continue
        r = evaluate(func, kin, scheme, L, nct, cls, '%s_L%dc%d' % (tag, L, nct), scan)
        if scan:
            for s_ in r:
                need |= s_
        else:
            diag += r
        print('order L=%d nct=%d: %d graphs (%.0fs)' % (L, nct, len(r), time.time() - t0), flush=True)
    if scan:
        print('NEED', sorted(tuple(int(x) for x in t) for t in need))
        return
    out = {'diag': [], 'one': {}, 'two': {}}
    for lab, order, val in diag:
        v = project(func, scheme, val, 2 - order)
        out['diag'].append((lab, order, v))
        tgt = out['one' if order == 1 else 'two']
        for k, x in v.items():
            tgt[k] = sp.expand(tgt.get(k, 0) + x)
    pickle.dump(out, open(os.path.join(feyn.HERE, 'res_%s.pkl' % tag), 'wb'))
    for lab, order, v in out['diag']:
        print('  [%d] %s' % (order, lab))
        for k, x in v.items():
            print('        %s = %s' % (k, sp.collect(x, [C2, CA, S2])))
    for o in ('one', 'two'):
        for k, x in out[o].items():
            x = sp.expand(x)
            mons = sorted({sp.Mul(*[f for f in t.as_ordered_factors() if f.has(C2) or f.has(CA) or f.has(S2)])
                           for t in sp.Add.make_args(x)}, key=str)
            for mon in mons:
                cc = sp.expand(sum(t / mon for t in sp.Add.make_args(x)
                                   if sp.Mul(*[f for f in t.as_ordered_factors() if f.has(C2) or f.has(CA) or f.has(S2)]) == mon))
                print('TOTAL %s %s %s [%s] = %s' % (tag, o, k, mon, sp.collect(cc, [ep, Ls], sp.factor)))
    print('total %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
