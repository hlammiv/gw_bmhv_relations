"""refL10 driver: FORM Lorentz algebra per graph -> exact nested integration (integ.py) -> Laurent series.
usage: python3 -I run.py [tests|A]"""
import os, sys, subprocess, re, pickle, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
import feyn, graphs, colour
from integ import *

FORM = os.path.expanduser('~/opt/form/bin/form')
HDR = os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')
FW = os.path.join(HERE, 'fw')
xi, cT, ce, c3, L = sp.symbols('xi cT ce c3 L')
iDk, iDq = sp.symbols('iDk iDq')
NC = (2, 3)


def run_form(expr, tag, s=0):
    feyn.REG.clear()
    # REG was filled while building expr strings; rebuild by scanning names
    names = set(re.findall(r'\b([bh][A-Za-z0-9]+)\b', expr))
    names = {n for n in names if n not in ('kb', 'kh', 'lb')}
    bar = sorted(n for n in names if n.startswith('b'))
    hat = sorted(n for n in names if n.startswith('h'))
    decl = []
    if bar:
        decl.append('Indices ' + ','.join('%s=4' % n for n in bar) + ';')
    if hat:
        decl.append('Indices ' + ','.join('%s=mh' % n for n in hat) + ';')
    out = os.path.join(FW, tag + '.out')
    prog = '\n'.join([open(HDR).read().rstrip(),
                      'Off statistics;',
                      'Symbols xi,mh,ep,cT,ce,c3,iDk,iDq,KBB,KBP,LBB,LBK,LBP,KHH,PP,Dk,Dq;',
                      *decl,
                      'Vectors kb,kh,p,lb;',
                      'Local F = i_*(%s);' % expr,
                      'tracen,1;',
                      '.sort',
                      'id kb.kb = KBB; id kb.p = KBP; id lb.lb = LBB; id kb.lb = LBK; id lb.p = LBP;',
                      'id kh.kh = KHH; id p.p = PP;',
                      'id KHH = Dk - KBB; id iDk = Dk^-1; id iDq = Dq^-1; id PP = -1; id mh = -2*ep;',
                      ('id KBP = (%d)*(Dq - Dk + 1)/2;' % s) if s else '',
                      '.sort',
                      'Format maple;',
                      '#write <%s> "%%E", F' % out,
                      '.end', ''])
    fn = os.path.join(FW, tag + '.frm')
    if os.path.exists(out):
        os.remove(out)
    open(fn, 'w').write(prog)
    r = subprocess.run([FORM, fn], cwd=FW, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-3000:])
        raise RuntimeError('FORM failed ' + tag)
    s = open(out).read().replace('\n', '').replace(' ', '').rstrip(';')
    s = s.replace('^', '**').replace('i_', 'I')
    loc = {n: sp.Symbol(n) for n in ('xi', 'mh', 'ep', 'cT', 'ce', 'c3', 'iDk', 'iDq', 'KBB', 'KBP', 'LBB', 'LBK',
                                     'LBP', 'KHH', 'PP')}
    loc['ep'] = ep; loc['I'] = sp.I
    for n in ('KBB', 'KBP', 'LBB', 'LBK', 'LBP', 'KHH', 'PP', 'Dk', 'Dq'):
        loc[n] = globals()[n]
    if s in ('', '0'):
        return sp.Integer(0)
    terms, depth, start = [], 0, 0
    for i, ch in enumerate(s):
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif ch in '+-' and depth == 0 and i > 0 and s[i - 1] not in '*/(^':
            terms.append(s[start:i]); start = i
    terms.append(s[start:])
    return sp.Add(*[sp.sympify(t, locals=loc) for t in terms if t not in ('', '+', '-')])


def colf(spec, cas):
    """f^{abc} coefficient divided by cas(N) (N-independence checked)"""
    vals = [colour.coef(spec, N) / cas(N) for N in NC]
    assert abs(vals[0] - vals[1]) < 1e-9, (spec, vals)
    v = vals[0]
    assert abs(v.imag) < 1e-12 or abs(v.real) < 1e-12
    re_ = sp.nsimplify(round(v.real, 12), rational=True)
    im_ = sp.nsimplify(round(v.imag, 12), rational=True)
    return re_ + sp.I * im_


def integrate_term(t, E):
    """returns (nloop, expr over base)"""
    E = sp.expand(E.subs({feyn_mh: d - 4}))
    E = E.subs({iDk: 1 / Dk, iDq: 1 / Dq})
    if t['inner']:
        typ, sig = t['inner']
        a, b = (1, 1) if typ == 'bub' else (2, 1)
        E = do_inner(E, a, b, sig)
        return 2, do_outer(E, t['s'], 1)
    return 1, do_outer(E, t['s'], 0)


feyn_mh = sp.Symbol('mh')
PER = []


def total(terms, cas, tag, tree_val):
    acc = {1: sp.Integer(0), 2: sp.Integer(0)}
    for n, t in enumerate(terms):
        E = run_form(t['form'], '%s_%d' % (tag, n), t['s'])
        if E == 0:
            continue
        c = colf(t['col'], cas) * sp.nsimplify(t['sym'])
        print('term', n, len(t['form']), flush=True)
        nl, v = integrate_term(t, E)
        PER.append((tag, n, nl, sp.expand(c * v)))
        acc[nl] += sp.expand(c * v)
    pickle.dump(acc, open(os.path.join(HERE, 'acc_%s.pkl' % tag), 'wb'))
    return finish(acc, tree_val)


def finish(acc, tree_val, order=0):
    res = sp.Integer(0)
    tl = laurent_rat(1 / tree_val, -2, 4)
    for nl in (1, 2):
        if acc[nl] == 0:
            continue
        S = laurent_eval(acc[nl], order + 3)
        B = sp.expand(base_series(nl, 6) * sp.series(sp.exp(-nl * ep * L), ep, 0, 7).removeO())
        Bd = {k: B.coeff(ep, k) for k in range(7)}
        S = lmul(lmul(S, Bd, order + 3), tl, order)
        res += sum(v * ep ** k for k, v in S.items())
    return sp.expand(res)


def series_ep(A, nl, order=0):
    """Laurent expansion of A (rational in ep, numeric denominator) x base x e^{-nl ep L} to ep^order"""
    num, den = sp.fraction(sp.together(A))
    dp = sp.Poly(sp.expand(den), ep)
    assert not dp.free_symbols - {ep}, dp
    cs = dp.all_coeffs()[::-1]
    k = next(i for i, c in enumerate(cs) if c != 0)
    D = cs[k:]
    nterm = order + k + 6
    inv = [sp.Integer(1) / D[0]]
    for n in range(1, nterm):
        sacc = sum(D[i] * inv[n - i] for i in range(1, min(n, len(D) - 1) + 1))
        inv.append(-sacc / D[0])
    npoly = sp.Poly(sp.expand(num), ep)
    ncs = {m[0]: c for m, c in npoly.terms()}
    B = sp.expand(base_series(nl, 5) * sp.series(sp.exp(-nl * ep * L), ep, 0, 6).removeO())
    Bc = [B.coeff(ep, i) for i in range(6)]
    out = 0
    for p_out in range(-6, order + 1):
        # coefficient of ep^p_out in ep^{-k} * num * inv * B
        acc = 0
        for i, ci in ncs.items():
            for j in range(len(inv)):
                r = p_out + k - i - j
                if 0 <= r < 6:
                    acc += ci * inv[j] * Bc[r]
        if acc != 0:
            out += sp.expand(acc) * ep ** p_out
    return out


def tree(proj):
    E = run_form(graphs.tree(proj), 'tree_' + proj)
    return sp.expand(E.subs({feyn_mh: d - 4, PP: -1}) / sp.I)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'tests'
    t0 = time.time()
    res = {}
    if what == 'tests':
        for proj in ('A', 'B1', 'B2'):
            tv = tree(proj)
            r = total(graphs.oneloop_YM(proj), lambda N: N, 'ym1' + proj, tv)
            print('one-loop YM', proj, 'tree =', tv, ' F =', sp.collect(sp.simplify(r), ep))
            res['ym1' + proj] = r
    if what == 'A':
        tv = tree('A')
        r = total(graphs.twoloop_A(), lambda N: N / 2, 'A2', tv)
        res['A2'] = r
        pickle.dump(PER, open(os.path.join(HERE, 'per_A2.pkl'), 'wb'))
        # per-pair locality: term order = [bub: 3 triangle lines, Q3 X(3), Q3 Y(3), Q1 X(3), Q1 Y(3)], same for ct,
        # then vertex 1, vertex 2, ct3
        nb = 15
        groups = {'tri-L31': [0], 'tri-L12': [1], 'tri-L23': [2], 'Q3X': [3, 4, 5], 'Q3Y': [6, 7, 8],
                  'Q1X': [9, 10, 11], 'Q1Y': [12, 13, 14]}
        for g, ids in groups.items():
            acc = {1: 0, 2: 0}
            for (_, n, nl, v) in PER:
                if n in ids or n - nb in ids:
                    acc[nl] += v
            rr = finish(acc, tv)
            print('pair', g, ' ep^-2:', sp.factor(rr.coeff(ep, -2)), ' L/ep:', sp.factor(rr.coeff(ep, -1).coeff(L)))
        acc = {1: 0, 2: 0}
        for (_, n, nl, v) in PER:
            if n >= 2 * nb:
                acc[nl] += v
        rr = finish(acc, tv)
        print('vertex+ct3  ep^-2:', sp.factor(rr.coeff(ep, -2)), ' L/ep:', sp.factor(rr.coeff(ep, -1).coeff(L)))
        for k in (-2, -1, 0):
            print('ep^%d :' % k, sp.factor(sp.expand(r).coeff(ep, k)))
    pickle.dump(res, open(os.path.join(HERE, 'res_%s.pkl' % what), 'wb'))
    print('time %.1f s' % (time.time() - t0))
