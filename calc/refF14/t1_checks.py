"""t1: exact small-T coefficients that justify the subtraction in rq.amp.
 (a) triangle, S = {}, nl = 1 (T^0 in d ln T): sum over pairings of tr[g5 ...] contracted with int dx s_i (exact
     Dirichlet moment int x_j = 1/6) must vanish for any r (int dx C2 = 0);
 (b) box, S = {}, nl = 2 (T^0): the x-independent tensor (pairings of four l's) must vanish (C4 = 0)."""
import os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import rq

rng = np.random.default_rng(3)
L = 'abcdefghijkl'


def tensor_T0(N, r, nl):
    R = list(range(N)); out = np.zeros((4,) * N, complex)
    for Lq in itertools.combinations(R, 2 * nl):
        free = [i for i in R if i not in Lq]
        for pr in rq._pairings(list(Lq)):
            lab = {}; it = iter(L[N:])
            for a, b in pr:
                l_ = next(it); lab[a] = l_; lab[b] = l_
            for i in free:
                lab[i] = next(it)
            sub = ''.join(L[i] + lab[i] for i in range(N))
            args = [rq.trace_tensor(2 * N)]
            ops = [sub]
            for i in free:      # exact int dx s_i over the (N-1)-simplex (volume 1/(N-1)!), int x_j = 1/N!
                from math import factorial
                si = sum((r[i] - r[j]) for j in range(N)) / factorial(N)
                args.append(si); ops.append(lab[i])
            out += np.einsum(','.join(ops) + '->' + L[:N], *args)
    return out


r3 = rng.normal(size=(3, 4)); r4 = rng.normal(size=(4, 4))
a = np.abs(tensor_T0(3, r3, 1)).max()
ref3 = np.abs(tensor_T0(3, r3, 0)).max()
b = np.abs(tensor_T0(4, r4, 2)).max()
print(f'RESULT t1 (a) triangle int dx C2: max |.| = {a:.1e} (scale of nl=0 tensor {ref3:.1e}); (b) box C4: max |.| = {b:.1e}')
sys.exit(0 if a < 1e-12 and b < 1e-12 else 1)
