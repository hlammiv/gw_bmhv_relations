"""SC4: row-by-row comparison with the worker code calc/trackL7 (res_*.pkl, data only) and with the E20 / E14 numbers;
Slavnov-Taylor identity at psibar(p)G(p)psi(0), c(p)psi(0), eta^0 from this code's own functions."""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from run import ep, xi, Ls, C2, CA, S2

HERE = os.path.dirname(os.path.abspath(__file__))
L7 = os.path.join(HERE, '..', 'trackL7')
R = sp.Rational
OK = []


def check(lbl, c):
    OK.append(bool(c))
    print('  [%s] %s' % ('AGREE' if c else 'DIFFER', lbl), flush=True)


def coef(x, mon):
    x = sp.expand(x)
    pw = sp.Poly(mon, C2, CA, S2).monoms()[0]
    return sp.expand(sum(t / mon for t in sp.Add.make_args(x) if t != 0 and sp.Poly(t, C2, CA, S2).monoms()[0] == pw))


def pole(x):
    return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] < 0))


def fin(x):
    return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] == 0))


def mine(tag):
    return pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % tag), 'rb'))


def theirs(tag):
    fn = os.path.join(L7, 'res_%s.pkl' % tag)
    return pickle.load(open(fn, 'rb')) if os.path.exists(fn) else None


def keymap(tag, d):
    """worker keys -> SC4 keys"""
    f = tag[0]
    out = {}
    for o in ('one', 'two'):
        x = d[o]
        if f == 'V':
            out[o] = dict(x)
        elif f in ('S', 'R'):
            out[o] = {'f0': x.get('S0', 0), 'f1': x.get('S1', 0)}
        elif f == 'G':
            out[o] = {'X': x.get('S0', 0), 'Y': sp.expand(x.get('S0', 0) + x.get('S1', 0))}
    return out


PCOL = {'C2^2': C2 ** 2, 'C2CA': C2 * CA, 'CA^2': CA ** 2}
SCOL = {'C2S2': C2 * S2, 'CAS2': CA * S2}
TARGET = {('V', 'P'): ('C2CA', 'CA^2'), ('V', 'S'): ('CAS2',), ('R', 'P'): ('C2CA', 'CA^2')}


def show(x):
    return sp.collect(sp.expand(x), [ep, Ls], sp.factor)


def main():
    tags = ['V1BP', 'V2BP', 'R1BP', 'R2BP', 'V1BS', 'V2BS', 'R1BS', 'R2BS', 'G1BS', 'S1BP', 'S1BS']
    print('=== row-by-row comparison with calc/trackL7 (full two-loop order: poles, L, zeta3; ep^0)')
    print('    (* = E20 single-code row that this note is about)')
    for t in tags:
        if not os.path.exists(os.path.join(HERE, 'res_%s.pkl' % t)):
            print('  missing res_%s.pkl' % t)
            continue
        A = mine(t)
        Bw = theirs(t)
        if Bw is None:
            print('  no worker file for %s' % t)
            continue
        Bw = keymap(t, Bw)
        cols = PCOL if t.endswith('P') else SCOL
        for o in ('one', 'two'):
            keys = sorted(set(A[o]) | set(Bw[o]))
            for k in keys:
                for cn, mon in cols.items():
                    if o == 'one' and cn not in ('C2^2', 'C2CA', 'CA^2'):
                        continue
                    if o == 'one':
                        mons = {'C2': C2, 'CA': CA}
                    else:
                        mons = {cn: mon}
                    for cn2, mon2 in mons.items():
                        a = coef(A[o].get(k, 0), mon2)
                        b = coef(Bw[o].get(k, 0), mon2)
                        star = '*' if (o == 'two' and (k[-1] == '1' or k == 'C0') and
                                       cn2 in TARGET.get((t[0], t[-1]), ())) else ' '
                        d = sp.expand(a - b)
                        check('%s %s %s %-3s [%s]%s  %s' % (star, t, o, k, cn2, '' if d == 0 else '  diff = %s' % show(d),
                                                             'pole-free' if (k[-1] == '1' or k == 'C0') and pole(a) == 0 else ''), d == 0)
                    if o == 'one':
                        break
    # explicit prints of the target rows (finite O(eta) parts)
    print('=== SC4 finite O(eta) parts of the E20 single-code rows (two loops incl. one-loop counterterm graphs)')
    for t, keys, cols in (('V1BP', ('A1', 'B1', 'C0'), ('C2CA', 'CA^2')), ('V2BP', ('A1', 'B1', 'C0'), ('C2CA', 'CA^2')),
                          ('V1BS', ('A1', 'B1', 'C0'), ('CAS2',)), ('V2BS', ('A1', 'B1', 'C0'), ('CAS2',)),
                          ('R1BP', ('f1',), ('C2CA', 'CA^2')), ('R2BP', ('f1',), ('C2CA', 'CA^2'))):
        if not os.path.exists(os.path.join(HERE, 'res_%s.pkl' % t)):
            continue
        A = mine(t)
        for k in keys:
            for cn in cols:
                mon = {**PCOL, **SCOL}[cn]
                x = coef(A['two'].get(k, 0), mon)
                print('  %s %s [%s] = %s%s' % (t, k, cn, show(x), '' if pole(x) == 0 else '   POLE!'))
    # Slavnov-Taylor identity, S2 colours: v = Sigma + R - Pi_c - (A + B)  (finite part; = K + B in BMHV)
    print('=== Slavnov-Taylor identity at psibar(p)G(p)psi(0), c(p)psi(0), eta^0, S2 colours (SC4 functions only)')
    E = {'C2S2': (16779 + 92 * xi - 471 * xi ** 2) / R(43200), 'CAS2': (444 * xi ** 2 - 6213 * xi - 16231) / R(86400)}
    for s in 'NB':
        need = ['S1%sS' % s, 'R2%sS' % s, 'G1%sS' % s, 'V2%sS' % s]
        if not all(os.path.exists(os.path.join(HERE, 'res_%s.pkl' % t)) for t in need):
            print('  missing %s' % need)
            continue
        Sg, Rr, Gg, Vv = [mine(t)['two'] for t in need]
        for cn, mon in SCOL.items():
            full = sp.expand(coef(Sg['f0'] + Rr['f0'] - Gg['X'] - Vv['A0'] - Vv['B0'], mon))
            v = fin(full)
            if s == 'N':
                check('NDR %s: (1+Pi_c)(A+B) = (1+Sigma)(1+R) exactly (poles and finite parts)' % cn, full == 0)
            else:
                print('  BMHV %s: violation (finite) = %s ; poles: %s' % (cn, sp.factor(v), show(pole(full))))
                check('BMHV %s violation = E20/E14 value %s' % (cn, sp.factor(E[cn])), sp.expand(v - E[cn]) == 0)
                if cn == 'CAS2':
                    K = (519 * xi ** 2 + 712 * xi - 16231) / R(86400)
                    B = -xi * (3 * xi + 277) / R(3456)
                    check('   = K[CAS2] (E12) + B[CAS2] (E14)', sp.expand(K + B - E[cn]) == 0)
                    print('      pieces (finite): Sigma %s, R %s, Pi_c %s, A+B %s' % tuple(
                        sp.factor(fin(coef(x, mon))) for x in (Sg['f0'], Rr['f0'], Gg['X'], Vv['A0'] + Vv['B0'])))
    # ST identity, pure-gauge colours (two loops incl. products of renormalized one-loop functions)
    print('=== Slavnov-Taylor identity, pure-gauge colours (extra check; one-loop functions renormalized with BM cts)')
    for s in 'NB':
        need = ['S1%sP' % s, 'R2%sP' % s, 'G1%sP' % s, 'V2%sP' % s]
        if not all(os.path.exists(os.path.join(HERE, 'res_%s.pkl' % t)) for t in need):
            print('  missing %s' % need)
            continue
        Sd, Rd, Gd, Vd = [mine(t) for t in need]
        lam = sp.Symbol('lam')

        def ren1(x, finct):
            x = sp.expand(sp.expand(x).subs(lam, 0))
            return sp.expand(x - pole(x) + finct)
        bm = s == 'B'
        Sg1 = ren1(Sd['one']['f0'], (5 + xi) / 6 * C2 if bm else 0)
        Rr1 = ren1(Rd['one']['f0'], -xi / 4 * CA if bm else 0)
        Pi1 = ren1(Gd['one']['X'], 0)
        W1 = ren1(Vd['one']['A0'] + Vd['one']['B0'], 0)
        v = sp.expand(Sd['two']['f0'] + Rd['two']['f0'] + Sg1 * Rr1 - Gd['two']['X'] - Vd['two']['A0'] - Vd['two']['B0'] - Pi1 * W1)
        v = sp.expand(sum(t for t in sp.Add.make_args(v) if t.as_coeff_exponent(ep)[1] <= 0))
        E14 = {'C2^2': (3 * xi ** 2 + 519 * xi + 4558) / R(1440), 'C2CA': -(891 * xi ** 2 + 8973 * xi + 84136) / R(17280),
               'CA^2': (-147 * xi ** 2 + 1534 * xi + 8853) / R(7680)}
        # one-loop poles of this code's functions; their cross product is what the pole-stripped product form omits
        P1 = [pole(sp.expand(sp.expand(x).subs(lam, 0))) for x in
              (Sd['one']['f0'], Rd['one']['f0'], Gd['one']['X'], Vd['one']['A0'] + Vd['one']['B0'])]
        PP = sp.expand(P1[0] * P1[1] - P1[2] * P1[3])
        for cn, mon in PCOL.items():
            x = coef(v, mon)
            pp2 = coef(PP, mon).coeff(ep, -2)
            if s == 'N':
                x0, x1, x2 = x.coeff(ep, 0), x.coeff(ep, -1), x.coeff(ep, -2)
                check('NDR %s: ST identity, finite part and 1/ep pole vanish (simple product form)' % cn,
                      sp.expand(x0) == 0 and sp.expand(x1) == 0)
                print('      residual 1/ep^2 term: %s' % sp.factor(x2))
                check('   residual 1/ep^2 = P(Sigma)P(R) - P(Pi_c)P(A+B), one-loop pole product omitted by the form',
                      sp.expand(x2 - pp2) == 0)
            else:
                print('  BMHV %s violation: finite %s ; poles %s' % (cn, sp.factor(fin(x)), show(pole(x))))
                check('   finite = K + B of E14 (%s)' % sp.factor(E14[cn]), sp.expand(fin(x) - E14[cn]) == 0)
                print('      BMHV 1/ep^2 term minus one-loop pole product: %s' % sp.factor(sp.expand(x.coeff(ep, -2) - pp2)))
    print('summary: %d comparisons, %d differ' % (len(OK), OK.count(False)))


if __name__ == '__main__':
    main()
