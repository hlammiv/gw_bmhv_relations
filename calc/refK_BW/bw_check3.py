"""Exact form of the C_2 remainder of BW (4.17) in HV (explicit tensors, D = 6, 8)."""
import numpy as np
from bw_check import structures, proj_single
def tens(pairs): return sum(np.kron(A, B) for A, B in pairs)
for D in (6, 8):
    S, Gp, g, one, g5 = structures(D, True); e = -(D - 4) / 2; H = range(4, D); B4 = range(4)
    T = {k: tens(S[k]) for k in ('tree', 'flip', 'Xa', 'Xb', 'Xc')}
    Q = -T['Xb'] / 2 + 4 * (4 - e - e**2) * T['tree'] + 4 * e * T['flip'] + (T['Xa'] - T['Xc']) / 2
    p1 = [(g[t] @ g[r] @ g[m] @ g5, g[t] @ g[r] @ g[m] @ g5) for t in B4 for r in B4 for m in H]
    p1n = [(g[t] @ g[r] @ g[m], g[t] @ g[r] @ g[m]) for t in B4 for r in B4 for m in H]
    p2 = [(g[m], g[m]) for m in H]; p3 = [(g[m] @ g5, g[m] @ g5) for m in H]
    T1, T1n, T2, T3 = map(tens, (p1, p1n, p2, p3))
    t4 = proj_single(S['tree'], Gp[:4])
    print(f"D={D}: |T1 - (T1n - 4 T2 + 4 T3)| = {abs(T1 - (T1n - 4*T2 + 4*T3)).max():.1e};"
          f" |Q + 4 T1n| = {abs(Q + 4*T1n).max():.1e};"
          f" |Q + 4 (T1 + 4 T2 - 4 T3)| = {abs(Q + 4*(T1 + 4*T2 - 4*T3)).max():.1e};"
          f" |Q + 4 (T1 + 2 T2 - 2 T3)| [as printed] = {abs(Q + 4*(T1 + 2*T2 - 2*T3)).max():.1e}")
    print("      projections (4D Gamma_+) / tree:  T1n", np.round(proj_single(p1n, Gp[:4]) / t4, 10),
          " T2", np.round(proj_single(p2, Gp[:4]) / t4, 10), " T3", np.round(proj_single(p3, Gp[:4]) / t4, 10))
