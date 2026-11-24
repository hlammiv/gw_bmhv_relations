"""Track L4: the BRST-source function Rbar(-p) c^b(0) psi(p) at one and two loops, general xi, BMHV (BM one-loop
counterterms incl. the finite -xi C_A/4 S_{Rbar c psi}) and NDR (MS-bar).

Two-loop diagrams (all 1PI graphs; external ghost at zero momentum on the last ghost vertex):
  a2 fermion self-energy on the internal fermion line, a3 abelian-type vertex correction, b three-gluon vertex,
  cg / cgh gluon / ghost loop on the gluon line, dl / dc two ghost-line gluons (ladder / crossed), e two ghost-line
  gluons into a three-gluon vertex, g1 ghost self-energy on the internal ghost line, g2 ghost-vertex correction;
  one-loop graph with one one-loop counterterm (fermion kinetic, fermion vertex, gluon two-point, ghost two-point,
  ghost vertex, Rbar c psi); C_A S_2: fermion-loop dressing of the gluon line (dressings of calc/trackL3, incl. BM's
  S_2 gluon counterterms).  (Graphs with the external ghost or psi at the Rbar vertex are one-particle reducible.)
Run: python -I rcpsi.py   (writes rcpsi.pkl)."""
import sys
import os
import time
import pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
from feyn import all_cts, cl, sE, sL, sXi, dressings, integ, intexp, colour_coeffs, Kv
from skel import rc1, RC2
from evalx import evaluate, numerators


def dressed_S2(sc):
    """C_A S_2: RC1 with its gluon line dressed; units a^2 C_A S_2"""
    d = rc1()
    g = d.gl[0]
    nums = numerators(d, 'RC', sc)[0]
    dens = list(d.dens)
    dens.remove(Kv)                       # the gluon's own denominator is supplied by the dressing
    col = colour_coeffs(d, 'b', (), 1)    # [C2, CA]
    assert col[0] == 0
    wCA = sp.expand(col[1] * d.fac)
    assert sp.im(wCA) == 0
    out = {}
    for nm, f, dd, gg, lp, mult in dressings(g['e1'], g['e2'], g['q'], sc):
        r = integ(nums + f, dens + dd, gg, lp)
        if mult is not None:
            r = r * mult
        out[nm] = sp.expand(wCA * intexp(r.series(0)))
    return out


def main():
    t0 = time.time()
    res = {}
    for sc in ('N', 'B'):
        d1 = rc1()
        one, _ = evaluate([d1], 'RC', sc, 'b', deg=1)
        two = [f() for f in RC2] + all_cts(rc1(), sc, R_vertex=True)
        tw, per = evaluate(two, 'RC', sc, 'b', deg=2)
        s2 = dressed_S2(sc)
        print('==== scheme', sc, '(%.0f s)' % (time.time() - t0))
        for k, v in one.items():
            print('  one loop %-5s %s' % (k, cl(v[0])))
        for k, v in tw.items():
            print('  two loops %-5s %s' % (k, cl(v[0])))
        print('  two loops CAS2  %s' % cl(sum(s2.values())))
        print('  per diagram:')
        for (nm, b), v in sorted(per.items()):
            print('     %-22s %-5s %s' % (nm, b, cl(v[0])))
        for k, v in s2.items():
            print('     S2 dressing %-8s %s' % (k, cl(v)))
        sys.stdout.flush()
        res[sc] = dict(one={k: v[0] for k, v in one.items()}, two={k: v[0] for k, v in tw.items()},
                       CAS2=sp.expand(sum(s2.values())), per=per, s2=s2)
    with open(os.path.join(HERE, 'rcpsi.pkl'), 'wb') as f:
        pickle.dump(res, f)
    print('total %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
