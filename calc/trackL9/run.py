"""Track L9 (GG4) driver (copy of calc/trackL8/run.py).  New funcs (BMHV, cls Q only):
      GGGE  GGG at (p,-p,0), d-dim external indices, p = pbar + phat to O(eta) (lam(:2)), 19 projections
      RGC   rho(p) G(0) c(p);  RGC2  rho(p) G(p) c(0);  CGC  cbar(p) G(0) c(p)   (lam(:4), as GG)
Original L8 docstring: Track L8 (GG3) driver.  Usage: python3 -I run.py <func> <scheme> <cls> [loops-list]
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
    if func == 'GGGE':
        return ['eg', 'eg2', 'eg3'], {'eg': P, 'eg2': vneg(P), 'eg3': {}}
    if func in ('RGC', 'CGC'):          # rho / cbar outgoing with p, gluon at zero momentum, ghost incoming with p
        return ['co', 'eg', 'ci'], {'co': P, 'eg': {}, 'ci': P}
    if func == 'RGC2':                  # gluon incoming with p, ghost at zero momentum
        return ['co', 'eg', 'ci'], {'co': P, 'eg': P, 'ci': {}}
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
        elif os.environ.get('L9_SPLIT'):
            # same chunk, one FORM job per expression (each cached), so a 1 h lock slot wastes at most one projection;
            # the joined result is stored under the chunk's own tag, so later runs see an ordinary cached chunk
            t0 = time.time()
            txt = ''
            for j, e in enumerate(exprs[c0:c0 + CHUNK]):
                st = '%s_s%d' % (tag, j)
                sprog = gen.form_program([e], scheme, loops, st + '.res')
                sc = os.path.join(gen.FW, st + '.res')
                sf = os.path.join(gen.FW, st + '.frm')
                if os.path.exists(sc + '.ok') and os.path.exists(sf) and open(sf).read() == sprog:
                    stxt = open(sc).read()
                else:
                    t1 = time.time()
                    stxt = gen.run_form(sprog, st)
                    open(sc + '.ok', 'w').write('ok')
                    print('   FORM %s %.1fs' % (st, time.time() - t1), flush=True)
                txt += stxt.strip() + '\n'
            open(cache, 'w').write(txt)
            open(old, 'w').write(prog)
            open(cache + '.ok', 'w').write('ok')
            print('   FORM %s (split) %.1fs' % (tag, time.time() - t0), flush=True)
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
    elif func == 'GGGE':
        gen.LAMORD, gen.EPMAX, extra = 2, 1, 1
    elif func in ('RGC', 'RGC2', 'CGC'):
        gen.LAMORD, gen.EPMAX, extra = 4, 2, 2
    else:
        gen.LAMORD, gen.EPMAX, extra = 2, 1, 1
    if os.environ.get('L8_MSBAR'):
        gen.MSBAR = int(os.environ['L8_MSBAR'])
    t0 = time.time()
    tb = '%s%s%s' % (func, scheme, cls) + ('m%d' % gen.MSBAR if os.environ.get('L8_MSBAR') else '')
    # sensitivity runs (sens.py): separate output and FORM cache tags, so the BM results are never overwritten
    tb += ('_sw' if os.environ.get('L7_SW') else '') + ('_nocte' if os.environ.get('L7_NO_CTE') else '')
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
