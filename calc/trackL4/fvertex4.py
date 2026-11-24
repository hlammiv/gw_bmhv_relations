"""Track L4: two-loop fermion self-energy and fermion-gluon vertex psibar(p) G^a_mu(0) psi(p), pure-gauge colour
structures C2^2, C2 C_A, C_A^2, general xi, BMHV (BM one-loop counterterms) and NDR (MS-bar).

Diagrams: every two-loop self-energy skeleton (rainbow, crossed, gluon loop, ghost loop, three-gluon) with the
zero-momentum external gluon inserted on every fermion, gluon and ghost propagator and on every three-gluon vertex
(-> four-gluon vertex), with the parent's symmetry factor; plus every one-loop vertex diagram (insertions into the
one-loop self-energy) with one one-loop counterterm (fermion kinetic, fermion-gluon vertex incl. the external one,
gluon two-point, three-gluon).  Fermion-loop (S_2) parts are in calc/trackL3.
Run: python -I fvertex4.py   (writes fvertex4.pkl)."""
import sys
import os
import time
import pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
from feyn import all_ext_insertions, all_cts, new_idx, cl, sE, sL, sXi
from skel import se1, SE2
from evalx import evaluate


def build(sc, mu):
    se_two = [f() for f in SE2]
    s1 = se1()
    se_ct = all_cts(s1, sc)
    v1 = all_ext_insertions(s1, mu)                  # one-loop vertex diagrams (abelian-type, non-abelian)
    v2 = []
    for d in se_two:
        v2 += all_ext_insertions(d, mu)
    v_ct = []
    for d in v1:
        v_ct += all_cts(d, sc)
    return dict(se1=[s1], se2=se_two + se_ct, v1=v1, v2=v2 + v_ct)


def main():
    t0 = time.time()
    out = {}
    for sc in ('N', 'B'):
        mu = new_idx()
        D = build(sc, mu)
        print('==== scheme', sc, ': %d one-loop vertex, %d two-loop vertex diagrams (incl. counterterms)'
              % (len(D['v1']), len(D['v2'])))
        se1t, _ = evaluate(D['se1'], 'SE', sc, None, deg=1)
        se2t, se2p = evaluate(D['se2'], 'SE', sc, None, deg=2)
        print('  (%.0f s) self-energy done' % (time.time() - t0))
        v1t, _ = evaluate(D['v1'], 'V', sc, 'a', mu=mu, deg=1)
        v2t, v2p = evaluate(D['v2'], 'V', sc, 'a', mu=mu, deg=2)
        print('  (%.0f s) vertex done' % (time.time() - t0))
        for k, v in se1t.items():
            print('  SE one loop  %-5s %s' % (k, cl(v[0])))
        for k, v in se2t.items():
            print('  SE two loops %-5s %s' % (k, cl(v[0])))
        for k, v in v1t.items():
            print('  V one loop   %-5s A = %s ; B = %s' % (k, cl(v[0]), cl(v[1])))
        for k, v in v2t.items():
            print('  V two loops  %-5s A = %s ; B = %s' % (k, cl(v[0]), cl(v[1])))
        print('  per diagram (two-loop vertex):')
        for (nm, b), v in sorted(v2p.items()):
            print('     %-28s %-5s A = %s ; B = %s' % (nm, b, cl(v[0]), cl(v[1])))
        sys.stdout.flush()
        out[sc] = dict(se1=se1t, se2=se2t, v1=v1t, v2=v2t, v2p=v2p, se2p=se2p)
    with open(os.path.join(HERE, 'fvertex4.pkl'), 'wb') as f:
        pickle.dump(out, f)
    print('total %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
