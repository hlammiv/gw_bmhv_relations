"""Chirality-flip (V_LR + V_RL) content of the HV structures of BW (4.5), by a double-trace LR projection.
Is the flip of (4.17), printed with colour C1+C2+C3, present in the cross-line diagrams themselves?"""
import numpy as np, sympy as sp
from bw_check import structures, fit
n, eps = sp.symbols('n epsilon')
def pLR(pairs, g, one, g5):
    tot = 0
    for s in range(4):
        L, R = g[s] @ (one + g5), g[s] @ (one - g5)
        for A, B in pairs:
            tot += np.trace(A @ L) * np.trace(B @ R) + np.trace(A @ R) * np.trace(B @ L)
    return tot
acc = {}
for D in (4, 6, 8, 10, 12):
    S, Gp, g, one, g5 = structures(D, True)
    t = pLR(S['flip'], g, one, g5)
    for k in ('tree', 'flip', 'Xa', 'Xb', 'Xc'):
        acc.setdefault(k, []).append(pLR(S[k], g, one, g5) / t)
for k, v in acc.items():
    p = fit(v, [0, 2, 4, 6, 8]); print(f"  flip coefficient in {k:5s}: n: {str(p):8s} eps: {sp.expand(p.subs(n, -2*eps))}")
print("  => (1/2)Xa has -4 eps * flip (the C1 term of (4.17)); Xb, Xc have none; the C2, C3 flips of (4.17) are\n"
      "     cancelled by the flip inside E_NDR = -(1/2)(C2+C3)(Xa - Xc) evaluated with HV Gamma.")
