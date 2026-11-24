"""Track L8 (GG3) driver.  Usage: python3 -I run.py <func> <scheme> <cls> [loops-list]
func  GG  (gluon two-point, eg(p) eg2(-p); BMHV with p = pbar + phat to O(eta^2) in the projections, lam(:4))
      GGG (three-gluon vertex at (p,-p,0); phat = 0)
      G   (ghost two-point, as Track L7; used only for the NDR Z-factor test)
scheme N (NDR) or B (BMHV);  cls Q (S2 colours: one closed fermion loop, fermion counterterms on it, or S2 gluon
counterterms Gs/3s/4s/4t) or P (pure Yang-Mills; only one loop is run, needed for the composition terms).
Writes res_<func><scheme><cls>.pkl = {'one': {proj: expr}, 'two': {proj: expr}, 'diag': [(label, order, {proj: expr})]}
with expr = raw projection of the sum of diagrams (GG: X^{mu nu} = i Pi^{mu nu}; GGG: X^{mu nu rho}, colour f^{abc}
stripped), polynomial in C2, CA, S2, xi, L = ln(-p^2/mu^2), z2, z3, Laurent in ep, polynomial in lam = sqrt(eta)
(BMHV GG only).  'two' = two-loop graphs + one-loop graphs with one one-loop counterterm (poles left in)."""
import sys, os, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import gen
from gen import P, vneg

ep, xi, Ls, C2, CA, S2, epi, cC2, cCA, cS2, lam = sp.symbols('ep xi L C2 CA S2 epi cC2 cCA cS2 lam')
CHUNK = 6


def extmom(func):
    if func == 'GG':
        return ['eg', 'eg2'], {'eg': P, 'eg2': vneg(P)}
    if func == 'GGG':
        return ['eg', 'eg2', 'eg3'], {'eg': P, 'eg2': vneg(P), 'eg3': {}}
    if func == 'G':
        return ['co', 'ci'], {'co': P, 'ci': P}
    raise ValueError(func)


def laurent(x, nmax):
    x = sp.expand(x)
    out = 0
    for t in sp.Add.make_args(x):
        c, e = t.as_coeff_exponent(ep)
        if e <= nmax:
            out += t
    return out


def graphs(func, loops, nct, cls):
    ext, em = extmom(func)
    out = []
    for c in gen.contents(ext, loops, nct, cls):
        out += gen.enumerate_graphs(ext, c, loops, cls)
    return out, em


def colour_expr(cf, basis):
    tot = 0
    for (re_, im_), b in zip(cf, basis):
        tot += (sp.Rational(re_.numerator, re_.denominator) + sp.I * sp.Rational(im_.numerator, im_.denominator)) \
            * sp.sympify(b.replace('^', '**'), locals={'C2': C2, 'CA': CA, 'S2': S2})
    return tot


def projlist(func, scheme):
    if func == 'G':
        return ['P1']
    return gen.projs(func, scheme)


def projstr(func, pn, scheme):
    if func == 'G':
        return '(i_)'
    return gen.projector(func, pn, scheme)


def evaluate(func, scheme, loops, nct, tagbase, cls, extra):
    gs, em = graphs(func, loops, nct, cls)
    if not gs:
        return []
    built = [gen.build(g, scheme, em, func) for g in gs]
    projs = projlist(func, scheme)
    exprs = []
    for di, b in enumerate(built):
        for ti, (cf, lor) in enumerate(b.terms):
            if all(c == (0, 0) for c in cf):
                continue
            for pn in projs:
                exprs.append(('d%dt%d%s' % (di, ti, pn), '%s*%s*%s*%s' % (projstr(func, pn, scheme), b.line, b.pref, lor)))
    res = {}
    for c0 in range(0, len(exprs), CHUNK):
        tag = '%s_%d' % (tagbase, c0 // CHUNK)
        cache = os.path.join(gen.FW, tag + '.res')
        prog = gen.form_program(exprs[c0:c0 + CHUNK], scheme, loops, tag + '.res')
        old = os.path.join(gen.FW, tag + '.frm')
        if os.path.exists(cache) and os.path.exists(old) and open(old).read() == prog and os.path.exists(cache + '.ok'):
            txt = open(cache).read()
        else:
            t0 = time.time()
            txt = gen.run_form(prog, tag)
            open(cache + '.ok', 'w').write('ok')
            print('   FORM %s %.1fs' % (tag, time.time() - t0), flush=True)
        res.update(gen.parse(txt))
    nmax = 2 - (loops + nct)          # one loop kept to ep^1, two-loop order to ep^0 (+ extra)
    out = []
    for di, b in enumerate(built):
        val = {pn: sp.Integer(0) for pn in projs}
        for ti, (cf, lor) in enumerate(b.terms):
            if all(c == (0, 0) for c in cf):
                continue
            ce = colour_expr(cf, b.basis)
            for pn in projs:
                val[pn] += ce * res['d%dt%d%s' % (di, ti, pn)]
        for pn in projs:
            v = sp.expand(val[pn].subs(epi, 1 / ep))
            v = laurent(v, nmax + extra)
            v = sp.expand(sum(laurent(v, nmax + extra - n) * (-loops * ep * Ls) ** n / sp.factorial(n) for n in range(0, 6)))
            v = laurent(v, nmax + extra)
            v = sp.expand(v.subs({cC2: C2, cCA: CA, cS2: S2}))
            assert sp.expand(v).coeff(lam, 1) == 0 and sp.expand(v).coeff(lam, 3) == 0, ('odd power of lam', b.label)
            val[pn] = v
        out.append((b.label, loops + nct, val))
    return out


def main():
    func, scheme, cls = sys.argv[1], sys.argv[2], sys.argv[3]
    orders = sys.argv[4].split(',') if len(sys.argv) > 4 else ['1', '2', 'c']
    if func == 'GG' and scheme == 'B':
        gen.LAMORD, gen.EPMAX, extra = 4, 2, 2
    elif func == 'GG':
        gen.LAMORD, gen.EPMAX, extra = 0, 2, 2
    elif func == 'GGG':
        gen.LAMORD, gen.EPMAX, extra = 0, 1, 1
    else:
        gen.LAMORD, gen.EPMAX, extra = 2, 1, 1
    if os.environ.get('L8_MSBAR'):
        gen.MSBAR = int(os.environ['L8_MSBAR'])
    t0 = time.time()
    tb = '%s%s%s' % (func, scheme, cls) + ('m%d' % gen.MSBAR if os.environ.get('L8_MSBAR') else '')
    diag = []
    if '1' in orders:
        diag += evaluate(func, scheme, 1, 0, tb + '_l1', cls, extra)
        print('one loop: %d graphs (%.0fs)' % (len(diag), time.time() - t0), flush=True)
    if '2' in orders:
        d2 = evaluate(func, scheme, 2, 0, tb + '_l2', cls, extra)
        print('two loops: %d graphs (%.0fs)' % (len(d2), time.time() - t0), flush=True)
        diag += d2
    if 'c' in orders:
        dc = evaluate(func, scheme, 1, 1, tb + '_ct', cls, extra)
        print('one loop x counterterm: %d graphs (%.0fs)' % (len(dc), time.time() - t0), flush=True)
        diag += dc
    out = {'diag': [], 'one': {}, 'two': {}}
    for label, order, v in diag:
        out['diag'].append((label, order, v))
        tgt = out['one' if order == 1 else 'two']
        for k, x in v.items():
            tgt[k] = sp.expand(tgt.get(k, 0) + x)
    pickle.dump(out, open(os.path.join(gen.HERE, 'res_%s.pkl' % tb), 'wb'))
    for label, order, v in out['diag']:
        print('  [%d] %s' % (order, label))
    for o in ('one', 'two'):
        for k, x in out[o].items():
            print('TOTAL %s %s %s = %s' % (tb, o, k, sp.collect(sp.expand(x), [lam, ep])))
    print('total %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
