"""Track B (revision, referee M2): the operator D' = Dhat_A S_A Dbar_A.

For ANY background (no assumption {Dbar,Dhat}=0):  D'^{-1} = Dbar_A^{-1} + Dhat_A^{-1},  so
   {g5, D'} = D' g5 R' D',   R' = 2 Dhat_A^{-1},   [R',g5]=0,
and R' is ultralocal in the barred (physical) coordinates because Dhat_A contains no barred derivative.
Also det D_A = det Dbar_A det Dhat_A / det D', and the Luescher Jacobian of D' is
   Tr[a g5 R' D'] = 2 Tr[a g5] - Tr[a {g5,D_A} S_A]      (same anomaly functional X_A).
Wilson fermions FAIL this version: R'_W = 2 W^{-1} (inverse of the Wilson term) is nonlocal in the physical directions.
Finite-matrix realisation as in check_operator_identities.py (generic background: links in all 6 directions).
"""
import numpy as np, itertools
from bmhv import Alg, clifford
rng = np.random.default_rng(31); alg = Alg(2); g = alg.g
Ls = (3, 3, 3, 3, 2, 1); nd = 6; sites = list(itertools.product(*[range(l) for l in Ls])); idx = {s: i for i, s in enumerate(sites)}; V = len(sites)
th = np.array([0.37, 0.59, 0.83, 1.07, 0.71, 1.13])[:, None] + 0.6 * rng.normal(size=(nd, V))
Db = np.zeros((V * 8, V * 8), complex); Dh = np.zeros_like(Db)
for s in sites:
    i = idx[s]
    for mu in range(nd):
        T = Db if mu < 4 else Dh
        f = list(s); f[mu] = (f[mu] + 1) % Ls[mu]; f = idx[tuple(f)]; b = list(s); b[mu] = (b[mu] - 1) % Ls[mu]; b = idx[tuple(b)]
        T[i*8:(i+1)*8, f*8:(f+1)*8] += 0.5 * np.exp(1j * th[mu][i]) * g[mu]
        T[i*8:(i+1)*8, b*8:(b+1)*8] -= 0.5 * np.exp(-1j * th[mu][b]) * g[mu]
G5 = np.kron(np.eye(V), alg.g5); nrm = lambda M: np.abs(M).max()
def ok(name, val, tol=1e-8, zero=True):
    good = val < tol if zero else val > 1e-4
    print(f"  {name:72s} {val:9.2e}  {'OK' if good else 'FAIL'}"); assert good
D = Db + Dh; S = np.linalg.inv(D); Dbi = np.linalg.inv(Db); Dhi = np.linalg.inv(Dh)
ok("generic background: {Dbar,Dhat} != 0 (expected nonzero)", nrm(Db @ Dh + Dh @ Db), zero=False)
Dp = Dh @ S @ Db
ok("D' = Dhat S Dbar = Dbar S Dhat", nrm(Dp - Db @ S @ Dh))
ok("D'^-1 = Dbar^-1 + Dhat^-1", nrm(np.linalg.inv(Dp) - Dbi - Dhi))
Rp = 2 * Dhi
ok("GW: {g5,D'} = D' g5 R' D',  R' = 2 Dhat^-1,  [R',g5]=0", max(nrm(G5 @ Dp + Dp @ G5 - Dp @ G5 @ Rp @ Dp), nrm(Rp @ G5 - G5 @ Rp)))
off = max(nrm(Rp[idx[s]*8:(idx[s]+1)*8, idx[t]*8:(idx[t]+1)*8]) for s in sites[:40] for t in sites if s[:4] != t[:4])
ok("R'(x,y) = 0 unless xbar = ybar  (ultralocal in the physical directions)", off, 1e-14)
a4 = rng.normal(size=Ls[:4]); al = np.diag(np.repeat([a4[s[:4]] for s in sites], 8))   # alpha(xbar)
ok("Tr[a g5 R' D'] = 2Tr[a g5] - Tr[a {g5,D}S]", abs(np.trace(al @ G5 @ Rp @ Dp) - 2 * np.trace(al @ G5) + np.trace(al @ (G5 @ D + D @ G5) @ S)))
ld = lambda M: np.linalg.slogdet(M)[1]
ok("log|det D| = log|det Dbar| + log|det Dhat| - log|det D'|", abs(ld(D) - ld(Db) - ld(Dh) + ld(Dp)) / abs(ld(D)))

print("Wilson fermions (4D, L=4, random U(1) links): Dbar_W = g5-odd part, W = g5-even part")
g4 = clifford(4); g5 = g4[0] @ g4[1] @ g4[2] @ g4[3]; L = 4
st = list(itertools.product(range(L), repeat=4)); ix = {s: i for i, s in enumerate(st)}; Vw = len(st); thw = 0.6 * rng.normal(size=(4, Vw))
Dw = np.zeros((Vw * 4, Vw * 4), complex)
for s in st:
    i = ix[s]; Dw[i*4:(i+1)*4, i*4:(i+1)*4] += 4.05 * np.eye(4)
    for mu in range(4):
        f = list(s); f[mu] = (f[mu] + 1) % L; f = ix[tuple(f)]; b = list(s); b[mu] = (b[mu] - 1) % L; b = ix[tuple(b)]
        Dw[i*4:(i+1)*4, f*4:(f+1)*4] += 0.5 * np.exp(1j * thw[mu][i]) * (g4[mu] - np.eye(4))
        Dw[i*4:(i+1)*4, b*4:(b+1)*4] += 0.5 * np.exp(-1j * thw[mu][b]) * (-g4[mu] - np.eye(4))
G5w = np.kron(np.eye(Vw), g5); W = (Dw + G5w @ Dw @ G5w) / 2; Dbw = (Dw - G5w @ Dw @ G5w) / 2
Dpw = W @ np.linalg.inv(Dw) @ Dbw; Rpw = 2 * np.linalg.inv(W)
ok("Wilson: {g5,D'_W} = D'_W g5 R'_W D'_W with R'_W = 2 W^-1 (algebra holds)", nrm(G5w @ Dpw + Dpw @ G5w - Dpw @ G5w @ Rpw @ Dpw))
o = ix[(0, 0, 0, 0)]; far = ix[(2, 2, 2, 2)]; near = ix[(1, 0, 0, 0)]
ok("Wilson: |R'_W(0,x)| at x=(1,0,0,0) (expected nonzero: NOT ultralocal)", nrm(Rpw[o*4:o*4+4, near*4:near*4+4]), zero=False)
ok("Wilson: |R'_W(0,x)| at x=(2,2,2,2) (expected nonzero)", nrm(Rpw[o*4:o*4+4, far*4:far*4+4]), zero=False)
print("ALL D' CHECKS PASSED: BMHV passes the 'R ultralocal in xbar' GW test for D', Wilson fermions fail it")
