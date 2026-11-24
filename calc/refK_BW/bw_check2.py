"""Follow-up to bw_check.py.
(1) Projection (4.21) with the four-dimensional Gamma_+ = bar-gamma (1+g5) (the reading consistent with (4.9)).
(2) What the C_2 remainder of (4.10) actually is in HV: least-squares fit on explicit tensors."""
import numpy as np, sympy as sp
from bw_check import structures, proj_single, fit, setup

n, eps = sp.symbols('n epsilon')
print("== 1. projection (4.21) with 4-dimensional Gamma_+ ==")
Ds = [4, 6, 8, 10, 12]; acc = {}
for D in Ds:
    S, Gp, g, one, g5 = structures(D, True)
    Gp4 = Gp[:4]
    S['Xb_unprimed'] = S['Xb'][:len(S['Xb']) // 2]; S['Xb_primed'] = S['Xb'][len(S['Xb']) // 2:]
    t = proj_single(S['tree'], Gp4)
    for k, v in S.items():
        acc.setdefault(k, []).append(proj_single(v, Gp4) / t)
    tD = proj_single(S['tree'], Gp)
    for k in ('Xb_unprimed', 'Xb_primed'):
        acc.setdefault(k + ' [D-dim G+]', []).append(proj_single(S[k], Gp) / tD)
for k, v in acc.items():
    p = fit(v, [D - 4 for D in Ds])
    print(f"  {k:26s} n: {str(p):22s} eps: {sp.expand(p.subs(n, -2*eps))}")

print("\n== 2. C_2 remainder: Q = -Xb/2 - A2*tree + 4 eps*flip + (Xa-Xc)/2  (should equal -4*[last bracket of (4.17)]) ==")
def tens(pairs): return sum(np.kron(A, B) for A, B in pairs)
for D in (6, 8):
    S, Gp, g, one, g5 = structures(D, True); e = -(D - 4) / 2
    H = range(4, D); B4 = range(4)
    T = {k: tens(S[k]) for k in ('tree', 'flip', 'Xa', 'Xb', 'Xc')}
    Q = -T['Xb'] / 2 + 4 * (4 - e - e**2) * T['tree'] + 4 * e * T['flip'] + (T['Xa'] - T['Xc']) / 2
    basis = {
      'bb h g5 (x) bb h g5 [same order]': tens([(g[t] @ g[r] @ g[m] @ g5, g[t] @ g[r] @ g[m] @ g5) for t in B4 for r in B4 for m in H]),
      'bb h (x) bb h':                   tens([(g[t] @ g[r] @ g[m], g[t] @ g[r] @ g[m]) for t in B4 for r in B4 for m in H]),
      'bb h g5 (x) bb h + sym':          tens([(g[t] @ g[r] @ g[m] @ g5, g[t] @ g[r] @ g[m]) for t in B4 for r in B4 for m in H]
                                              + [(g[t] @ g[r] @ g[m], g[t] @ g[r] @ g[m] @ g5) for t in B4 for r in B4 for m in H]),
      'h (x) h':                         tens([(g[m], g[m]) for m in H]),
      'h g5 (x) h g5':                   tens([(g[m] @ g5, g[m] @ g5) for m in H]),
      'h g5 (x) h + sym':                tens([(g[m] @ g5, g[m]) for m in H] + [(g[m], g[m] @ g5) for m in H]),
      'hh Gamma (x) hh Gamma':           tens(S['HHb']),
      'hh Gamma (x) Gamma hh (rev)':     tens(S['HHc']),
      'tree':                            T['tree'],
      'flip':                            T['flip'],
    }
    names = list(basis); A = np.stack([basis[k].ravel() for k in names], axis=1)
    c, *_ = np.linalg.lstsq(A, Q.ravel(), rcond=None)
    r = np.abs(A @ c - Q.ravel()).max()
    print(f"  D={D} (eps={e}): fit residual {r:.1e}")
    for k, v in zip(names, c):
        if abs(v) > 1e-9: print(f"      {v.real:+.4f}  {k}")
