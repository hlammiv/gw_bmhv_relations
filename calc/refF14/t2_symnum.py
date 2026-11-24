"""t2: symbolic-exact transverse (rq.transverse) against the plain numerical word sum (rq.transverse_num, itself
checked against Fock matrices in t0) on random moderate-T grids, Z4-type kh (Khat = 0, 3 directions) and generic
Khat != 0; all S / one c.  Also the small-T behaviour: max |TF(S)| * T^{|S|} at T = e^{-18}."""
import os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rq
rng = np.random.default_rng(11)
V = np.array([[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1], [0.3, -0.1, 0.4], [-0.6, -0.7, -0.2]])
worst = 0.0
for kh, Kz in ((V, [True] * 3), (V + 0.1 * rng.normal(size=V.shape), [False] * 3)):
    x = rng.dirichlet(np.ones(4), size=50); T = rng.uniform(0.3, 3, 50); w = 0.8
    ar = rq.Arcs([2 * w * x[:, i] * T for i in range(4)])
    for pol in ([None] * 4, [1, None, None, None], [None, 2, None, None]):
        par = sum(p is not None for p in pol) % 2
        for m in range(5):
            if m % 2 != par:
                continue
            for S in itertools.combinations(range(4), m):
                a = rq.transverse(ar, kh, w, pol, frozenset(S), Kz)
                b = rq.transverse_num(ar, kh, w, pol, frozenset(S), Kz)
                e = np.abs(np.asarray(a) - np.asarray(b)).max() / max(np.abs(np.asarray(b)).max(), 1e-12)
                worst = max(worst, e)
print(f"RESULT t2 z-polynomial vs plain numeric worst {worst:.1e}")
x = rng.dirichlet(np.ones(4), size=200); T = np.exp(-18.0)
ar = rq.Arcs([2 * x[:, i] * T for i in range(4)])
for S in ((0, 1), (0, 2), (0, 1, 2, 3)):
    a = np.asarray(rq.transverse(ar, V, 1.0, [None] * 4, frozenset(S), [True] * 3))
    b = np.asarray(rq.transverse_num(ar, V, 1.0, [None] * 4, frozenset(S), [True] * 3))
    print(f'T=e^-18 S={S}: max|TF_sym| T^{len(S)//2*1} = {np.abs(a).max()*T**(len(S)//2):.2e}, |sym - num| T^.. = {np.abs(a-b).max()*T**(len(S)//2):.2e}')
sys.exit(0 if worst < 1e-9 else 1)
