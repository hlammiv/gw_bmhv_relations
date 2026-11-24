"""Track L6 driver.  Usage: python3 -I run.py <func> <kin> <scheme> [chunk]
func = S (psibar psi), V (psibar G psi), G (cbar c);  kin: V: 1 = psibar(p) G(0) psi(p), 2 = psibar(p) G(p) psi(0);
S, G: kin = 1.  scheme N (NDR) or B (BMHV).  Writes res_<func><kin><scheme>.pkl:
  {'one': {proj: expr}, 'two': {proj: expr}, 'diag': [(label, order, {proj: expr})]}
expr = polynomial in C2, CA with Laurent coefficients in ep (truncated at ep^1 for one loop, ep^0 for two loops),
xi, L = ln(-p^2/mu^2), z2, z3.  Ratios to the tree, units a^loops.  'two' = two-loop graphs + one-loop graphs with one
one-loop counterterm (no two-loop counterterm: poles are left in)."""
import sys, os, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import gen
from gen import P

ep, xi, Ls, C2, CA, epi, cC2, cCA = sp.symbols('ep xi L C2 CA epi cC2 cCA')
CHUNK = 12


def extmom(func, kin):
    if func == 'S':
        return ['eo', 'ei'], {'eo': P, 'ei': P}
    if func == 'G':
        return ['co', 'ci'], {'co': P, 'ci': P}
    if func == 'R':      # Rbar(-p) c psi: kin 1 = c(0) psi(p), kin 2 = c(p) psi(0)
        if kin == 1:
            return ['ei', 'ci'], {'ei': P, 'ci': {}, 'src': P}
        return ['ei', 'ci'], {'ei': {}, 'ci': P, 'src': P}
    if kin == 1:
        return ['eo', 'ei', 'eg'], {'eo': P, 'ei': P, 'eg': {}}
    return ['eo', 'ei', 'eg'], {'eo': P, 'ei': {}, 'eg': P}


def laurent(x, nmax):
    """truncate a Laurent polynomial in ep at ep^nmax"""
    x = sp.expand(x)
    out = 0
    for t in sp.Add.make_args(x):
        c, e = t.as_coeff_exponent(ep)
        if e <= nmax:
            out += t
    return out


def graphs(func, kin, loops, nct):
    ext, em = extmom(func, kin)
    out = []
    for c in gen.contents(ext, loops, nct):
        out += gen.enumerate_graphs(ext, c, loops)
    return out, em


def colour_expr(cf, basis):
    tot = 0
    for (re_, im_), b in zip(cf, basis):
        tot += (sp.Rational(re_.numerator, re_.denominator) + sp.I * sp.Rational(im_.numerator, im_.denominator)) \
            * sp.sympify(b.replace('^', '**'), locals={'C2': C2, 'CA': CA})
    return tot


def evaluate(func, kin, scheme, loops, nct, tagbase):
    gs, em = graphs(func, kin, loops, nct)
    built = [gen.build(g, scheme, em, func) for g in gs]
    projs = list(gen.PROJ[func])
    exprs = []
    for di, b in enumerate(built):
        for ti, (cf, lor) in enumerate(b.terms):
            if all(c == (0, 0) for c in cf):
                continue
            for pn in projs:
                exprs.append(('d%dt%d%s' % (di, ti, pn), '%s*%s*%s*%s' % (gen.projector(func, pn, scheme), b.line, b.pref, lor)))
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
    nmax = 2 - (loops + nct)          # one loop kept to ep^1, two-loop order to ep^0
    out = []
    scale = sum((-loops * ep * Ls) ** n / sp.factorial(n) for n in range(0, 7))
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
            v = laurent(v, nmax + 1)
            v = sp.expand(sum(laurent(v, nmax + 1 - n) * (-loops * ep * Ls) ** n / sp.factorial(n) for n in range(0, 5)))
            v = laurent(v, nmax + 1)
            v = sp.expand(v.subs({cC2: C2, cCA: CA}))
            assert sp.im(v) == 0 or not v.has(sp.I), (b.label, v)
            val[pn] = v
        out.append((b.label, loops + nct, val))
    return out


def AB(scheme, val, nmax):
    P1, P2 = val['P1'], val['P2']
    if scheme == 'B':
        return laurent(sp.expand((P1 - P2) / 3), nmax), laurent(sp.expand((4 * P2 - P1) / 3), nmax)
    inv = sum(sp.Rational(1, 3) * (2 * ep / 3) ** n for n in range(0, 8))       # 1/(d-1), d = 4-2ep
    A = laurent(sp.expand((P1 - P2) * inv), nmax)
    B = laurent(sp.expand(((4 - 2 * ep) * P2 - P1) * inv), nmax)
    return A, B


def main():
    func, kin, scheme = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    t0 = time.time()
    tb = '%s%d%s' % (func, kin, scheme)
    diag = []
    diag += evaluate(func, kin, scheme, 1, 0, tb + '_l1')
    print('one loop: %d graphs (%.0fs)' % (len(diag), time.time() - t0), flush=True)
    d2 = evaluate(func, kin, scheme, 2, 0, tb + '_l2')
    print('two loops: %d graphs (%.0fs)' % (len(d2), time.time() - t0), flush=True)
    dc = evaluate(func, kin, scheme, 1, 1, tb + '_ct')
    print('one loop x counterterm: %d graphs (%.0fs)' % (len(dc), time.time() - t0), flush=True)
    diag += d2 + dc
    out = {'diag': [], 'one': {}, 'two': {}}
    for label, order, val in diag:
        nmax = 2 - order
        if func == 'V':
            A, B = AB(scheme, val, nmax)
            v = {'A': A, 'B': B}
        else:
            v = {'S': laurent(val['P1'], nmax)}
        out['diag'].append((label, order, v))
        tgt = out['one' if order == 1 else 'two']
        for k, x in v.items():
            tgt[k] = sp.expand(tgt.get(k, 0) + x)
    pickle.dump(out, open(os.path.join(gen.HERE, 'res_%s.pkl' % tb), 'wb'))
    for label, order, v in out['diag']:
        print('  [%d] %s' % (order, label))
        for k, x in v.items():
            print('        %s = %s' % (k, sp.collect(x, [C2, CA])))
    for o in ('one', 'two'):
        for k, x in out[o].items():
            x = sp.expand(x)
            for mon in sorted({sp.Mul(*[f for f in t.as_ordered_factors() if f.has(C2) or f.has(CA)]) for t in sp.Add.make_args(x)}, key=str):
                print('TOTAL %s %s %s [%s] = %s' % (tb, o, k, mon, sp.collect(sp.expand(x.coeff(mon) if mon != 1 else x), ep)))
    print('total %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
