"""Referee refL8: C2 S2 part of the BMHV gluon two-point function at p-hat != 0,
to O(eta), eta = phat^2/p^2, general xi.  Gives a1, a2, a3 (Gbar boxhat Gbar)
and the non-local probe.  Usage: python3 -I run_eta.py"""
import os, sys, pickle
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen, run
from gen import ep, xi, L, ctS, ctV, z3

eta = sp.Symbol('eta')


def main():
    log = open(os.path.join(gen.HERE, 'run_eta.out'), 'w')
    tot = run.run_proc('GG', 'E', log)
    R = pickle.load(open(os.path.join(gen.HERE, 'results.pkl'), 'rb'))
    X, A = R[('sub', 'B')]
    pole = lambda e: sp.expand(e).coeff(ep, -1) / ep
    cS = sp.expand(sp.I * pole(X) + sp.Rational(5, 6) + xi / 6)
    cV = sp.expand(sp.I * pole(A))

    def S(e, hi):
        return sp.expand(sp.series(sp.expand(e), ep, 0, hi + 1).removeO())

    def dec(P):
        Cg_over_p2 = sp.expand(sp.I * (P["Pg"] - P["Ppp"]) / 3)  # p^2 = -1 (Minkowski, Q_E^2 = 1)
        Cg = -sp.I * (P['Pg'] - P['Ppp']) / 3
        Cpp = -sp.I * P['Ppp'] - Cg
        Cpp_over_pb2 = Cpp / (-(1 - eta))
        c0 = Cg_over_p2.coeff(eta, 0); c1 = Cg_over_p2.coeff(eta, 1)
        a1 = -c0; a3 = -c0 - c1
        b = sp.expand(sp.series(Cpp_over_pb2, eta, 0, 2).removeO())
        return {'a1': a1, 'a3': a3, 'a2': b.coeff(eta, 0), 'nl_pp1': b.coeff(eta, 1)}

    one = {k: sp.expand(v) * sp.exp(-ep * L) for k, v in tot['one'].items()}
    two = {}
    for k in tot['two']:
        v = tot['two'][k] * sp.exp(-2 * ep * L) + (tot['ctS'][k] + tot['ctV'][k]) * sp.exp(-ep * L)
        two[k] = sp.expand(v.subs({ctS: cS, ctV: cV}))
    f1 = {k: S(v, 0) for k, v in dec({kk: sp.expand(vv) for kk, vv in one.items()}).items()}
    f2 = {k: S(v, 0) for k, v in dec(two).items()}
    pickle.dump({'one': f1, 'two': f2}, open(os.path.join(gen.HERE, 'results_eta.pkl'), 'wb'))
    for lab, f in (('one loop (S2)', f1), ('two loop (C2 S2)', f2)):
        log.write(f'== {lab}\n')
        for k, v in f.items():
            v = sp.expand(v)
            pl = sp.factor(v.coeff(ep, -2)) / ep ** 2 + sp.factor(v.coeff(ep, -1)) / ep
            log.write(f'  {k}: poles {pl} | fin {sp.collect(sp.expand(v.coeff(ep, 0)), [L, z3])}\n')
    log.close()
    print(open(os.path.join(gen.HERE, 'run_eta.out')).read().split('== one loop')[1])


if __name__ == '__main__':
    main()
