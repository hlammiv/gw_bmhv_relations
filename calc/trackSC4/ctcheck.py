"""SC4: one-loop checks of the counterterm input with this code's own one-loop functions.
(a) singular counterterms = - one-loop poles (ratio convention) for psibar psi, psibar G psi (both kin), Rbar c psi
    (both kin), cbar c, cbar G c, GG (pure YM, d-dim; and the S2 fermion bubble in BMHV including the evanescent
    gbar phat^2 pole), GGG (pure YM; S2 triangle in BMHV);
(b) finite counterterms: Ward identity A - f at kin 1 (C2) = (5+xi)/6 (BM's finite psibar psi counterterm);
    one-loop ST identity at kin 2 (CA): Pi_c + A + B - f - R = -xi/4 (BM's finite Rbar c psi counterterm);
    S2 bubble: non-transverse finite part = -(1/3) gbar qbar^2 x kappa (BM's 1/3 gbar qbar^2 restores it);
(c) one-loop O(eta) parts vs. the values printed in derivation/trackL/trackL_phat.tex (two-code there)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import run, feyn
from run import ep, xi, Ls, C2, CA, S2, lam

OK = []


def check(lbl, c):
    OK.append(bool(c))
    print('  [%s] %s' % ('PASS' if c else 'FAIL', lbl), flush=True)


def coef(x, mon):
    x = sp.expand(x)
    return sp.expand(sum(t / mon for t in sp.Add.make_args(x)
                         if sp.Mul(*[f for f in t.as_ordered_factors() if f.has(C2) or f.has(CA) or f.has(S2)]) == mon))


def pole(x):
    return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] < 0))


def fin(x):
    return sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] == 0))


def one(func, kin, scheme, cls='P'):
    tag = 'chk_%s%d%s%s' % (func, kin, scheme, cls)
    d = run.evaluate(func, kin, scheme, 1, 0, cls, tag)
    tot = {}
    for _, order, val in d:
        for k, v in run.project(func, scheme, val, 1).items():
            tot[k] = sp.expand(tot.get(k, 0) + v)
    return tot


def main():
    print('=== (a) one-loop poles = - singular counterterms (ratio convention)')
    for s in 'NB':
        S = one('S', 1, s)
        check('%s psibar psi pole = xi C2/ep  (Fk = -xi C2/ep)' % s, sp.expand(pole(S['f0']) - xi * C2 / ep) == 0)
        for kin in (1, 2):
            V = one('V', kin, s)
            check('%s vertex kin %d pole = xi C2/ep + (3+xi)/4 CA/ep  (Fv)' % (s, kin),
                  sp.expand(pole(V['A0']) - xi * C2 / ep - (3 + xi) * CA / (4 * ep)) == 0)
            check('%s vertex kin %d: B0 has no pole' % (s, kin), pole(V['B0']) == 0)
            R = one('R', kin, s)
            check('%s Rbar c psi kin %d pole = xi CA/(2 ep)  (Rv)' % (s, kin), sp.expand(pole(R['f0']) - xi * CA / (2 * ep)) == 0)
        G = one('G', 1, s)
        check('%s ghost pole = (xi-3) CA/(4 ep)  (Ck = (3-xi)/4 CA/ep)' % s, sp.expand(pole(G['X']) - (xi - 3) * CA / (4 * ep)) == 0)
    # ghost-gluon vertex cbar(p) G(p) c(0): ratio pole = xi/2 CA/ep
    W = one('CGC', 1, 'N')
    check('cbar G c pole = xi CA/(2 ep)  (Cv = -xi/2 CA/ep)', sp.expand(pole(W['W']) - xi * CA / (2 * ep)) == 0)
    # pure YM gluon self-energy (d-dim): graph = -Pi (q^2 delta - qq) + longitudinal; Q2 = p.Pi.p must vanish
    GGv = one('GG', 1, 'N')
    d = 4 - 2 * ep
    Pi = sp.expand(sp.series(-GGv['Q1'] / (d - 1), ep, 0, 2).removeO())
    check('pure YM gluon self-energy transverse (p.Pi.p = 0 to O(ep))', sp.expand(GGv['Q2']) == 0)
    check('pure YM gluon self-energy pole = -(13/6 - xi/2) CA/ep  (Gg)', sp.expand(pole(Pi) + (sp.Rational(13, 6) - xi / 2) * CA / ep) == 0)
    print('    Pi (pure YM, NDR) = %s' % sp.collect(Pi, [ep, Ls]))
    GGb = one('GG', 1, 'B')
    Pib = sp.expand(sp.series(-GGb['Q1'] / (d - 1), ep, 0, 2).removeO())
    check('pure YM gluon self-energy identical in BMHV', sp.expand(Pib.coeff(lam, 0) - Pi) == 0 and sp.expand(GGb['Q2']) == 0)
    # GGG at (p, -p, 0): ratio = graph.W/(i 6 (d-1)) (projector already contains 1/i)
    for s in 'NB':
        T = one('GGG', 1, s)
        r = sp.expand(sp.series(T['W'].coeff(lam, 0) if s == 'B' else T['W'], ep, 0, 1).removeO() / 1)
        r = sp.expand(sp.series(r / (6 * (d - 1)), ep, 0, 1).removeO())
        check('%s three-gluon pole = -(17/12 - 3xi/4) CA/ep  (3c)' % s, sp.expand(pole(r) + (sp.Rational(17, 12) - sp.Rational(3, 4) * xi) * CA / ep) == 0)
    # S2: fermion bubble and triangle
    print('=== S2 fermion loop, one loop')
    for s in 'NB':
        Gs = one('GG', 1, s, 'S')
        if s == 'N':
            Pis = sp.expand(sp.series(-Gs['Q1'] / (d - 1), ep, 0, 2).removeO())
            check('N fermion bubble transverse', sp.expand(Gs['Q2']) == 0)
            check('N fermion bubble pole = +(2/3) S2/ep  (Gs NDR = -(2/3) S2/ep x tree = +(2/3)/ep S2 T, kappa = +1)',
                  sp.expand(pole(Pis) - sp.Rational(2, 3) * S2 / ep) == 0)
        else:
            Q = {k: sp.expand(v) for k, v in Gs.items()}
            check('B fermion bubble purely barred (phat.Pi.phat = p.Pi.phat = 0)', Q['Q3'] == 0 and Q['Q4'] == 0)
            # graph = a gbar + b pbar pbar:  Q1 = 4a + b(1-eta), Q2 = a(1-eta) + b(1-eta)^2  (eta = lam^2)
            a, b = sp.symbols('a b')
            q1 = [Q['Q1'].coeff(lam, 0), Q['Q1'].coeff(lam, 2)]
            q2 = [Q['Q2'].coeff(lam, 0), Q['Q2'].coeff(lam, 2)]
            a0 = sp.expand((q1[0] - q2[0]) / 3); b0 = sp.expand((4 * q2[0] - q1[0]) / 3)
            # O(eta): 4 a1 + b1 - b0 = q1[1];  a1 - a0 + b1 - 2 b0 = q2[1]
            a1 = sp.expand((q1[1] - q2[1] - a0 - b0) / 3); b1 = sp.expand(q1[1] - 4 * a1 + b0)
            print('    BMHV bubble: a0 = %s\n                 b0 = %s\n                 a1 = %s\n                 b1 = %s' % tuple(
                sp.collect(x, [ep, Ls]) for x in (a0, b0, a1, b1)))
            # counterterm rule (kappa = 1): (2/(3ep) - 5/6) Tbar + 1/(3ep) gbar qhat^2 + (1/3) gbar qbar^2,
            # Tbar = gbar (1-eta) - pbar pbar: singular part cancels the bubble pole
            check('B bubble poles: a0 = -2/(3ep), b0 = +2/(3ep), a1 = +1/(3ep), b1 = 0 (cancelled by kappa = +1 ct incl. '
                  'the evanescent (1/(3ep)) gbar qhat^2)',
                  sp.expand(pole(a0) + sp.Rational(2, 3) * S2 / ep) == 0 and sp.expand(pole(b0) - sp.Rational(2, 3) * S2 / ep) == 0
                  and sp.expand(pole(a1) - sp.Rational(1, 3) * S2 / ep) == 0 and pole(b1) == 0)
            r0 = sp.expand(fin(a0) + fin(b0))
            check('B bubble non-transverse finite part (a0 + b0) = -1/3 S2 (BM finite 1/3 gbar qbar^2 restores it)',
                  sp.expand(r0 + S2 / 3) == 0)
            print('    non-transverse O(eta) finite part a1 + b1 - b0 = %s (ct gives -1/3)' % sp.expand(fin(a1) + fin(b1) - fin(b0)))
        T = one('GGG', 1, s, 'S')
        r = sp.expand(T['W'].coeff(lam, 0) if s == 'B' else T['W'])
        r = sp.expand(sp.series(r / (6 * (d - 1)), ep, 0, 1).removeO())
        check('%s fermion triangle (both orientations) pole = +2/3 S2/ep  (3s = -2/3 S2/ep)' % s,
              sp.expand(pole(r) - sp.Rational(2, 3) * S2 / ep) == 0)
    print('=== (b) finite counterterms from the one-loop Ward / ST identities (BMHV)')
    S = one('S', 1, 'B'); V1 = one('V', 1, 'B'); V2 = one('V', 2, 'B'); R2 = one('R', 2, 'B'); G = one('G', 1, 'B')
    w = coef(sp.expand(fin(V1['A0'] - S['f0']).subs(lam, 0)), C2)
    check('C2 part of A0(kin 1) - f0 = (5+xi)/6 (finite psibar psi ct)', sp.expand(w - (5 + xi) / 6) == 0)
    v = sp.expand(fin(G['X'] + V2['A0'] + V2['B0'] - S['f0'] - R2['f0']))
    check('ST one loop: Pi + A + B - f - R = (5+xi)/6 C2 - xi/4 CA (finite psibar psi and Rbar c psi cts)',
          sp.expand(v - (5 + xi) / 6 * C2 + xi / 4 * CA) == 0)
    vN = sp.expand(fin(one('G', 1, 'N')['X'] + one('V', 2, 'N')['A0'] + one('V', 2, 'N')['B0'] - one('S', 1, 'N')['f0'] - one('R', 2, 'N')['f0']))
    check('NDR one-loop ST identity exact', vN == 0)
    print('=== (c) one-loop O(eta) parts (trackL_phat.tex values, two-code there)')
    check('psibar psi f1 = (xi-1)/6 C2 + ep (xi-1)(5-3L)/18 C2', sp.expand(S['f1'] - (xi - 1) / 6 * C2 - ep * (xi - 1) * (5 - 3 * Ls) / 18 * C2) == 0)
    check('kin 2 vertex A1 = (5xi+7)/12 C2 + (3xi^2-11xi-16)/48 CA (ep^0)',
          sp.expand(fin(V2['A1']) - (5 * xi + 7) / 12 * C2 - (3 * xi ** 2 - 11 * xi - 16) / 48 * CA) == 0)
    check('kin 2 vertex C0 = (xi-1)(3xi+29)/24 CA (ep^0)', sp.expand(fin(V2['C0']) - (xi - 1) * (3 * xi + 29) / 24 * CA) == 0)
    R1 = one('R', 1, 'B')
    check('Rbar c(p) psi(0) f1 = CA/4 (ep^0)', sp.expand(fin(R2['f1']) - CA / 4) == 0)
    print('    one-loop O(eta) (ep^0 and ep^1):')
    for nm, X in (('S f1', S['f1']), ('V1 A1', V1['A1']), ('V1 B1', V1['B1']), ('V1 C0', V1['C0']), ('V2 A1', V2['A1']),
                  ('V2 B1', V2['B1']), ('V2 C0', V2['C0']), ('R1 f1', R1['f1']), ('R2 f1', R2['f1'])):
        print('      %s = %s' % (nm, sp.collect(sp.expand(X), [C2, CA], lambda y: sp.collect(y, [ep, Ls], sp.factor))))
    print('summary: %d checks, %d failed' % (len(OK), OK.count(False)))


if __name__ == '__main__':
    main()
