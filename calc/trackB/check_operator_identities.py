"""Track B, Sec. 2-3: operator identities for the gauged BMHV operator, checked on finite matrices.

Realisation: naive (central-difference) covariant lattice derivative on a periodic lattice in 4+2
dimensions with compact U(1) links.  Doublers are irrelevant: only the ALGEBRAIC identities are tested
(they hold for any D = Dbar + Dhat with {g5,Dbar}=0, [g5,Dhat]=0).
 '4D background'   : links only in barred directions, depending only on barred coordinates.
 'generic background': links in all 6 directions depending on all coordinates (F_{bar hat} != 0).
"""
import numpy as np, itertools
from bmhv import Alg

rng = np.random.default_rng(7)
alg = Alg(2); g, g5s = alg.g, alg.g5
Ls = (3, 3, 3, 3, 2, 1); nd = 6; V = int(np.prod(Ls))   # 162 sites x 8 spinor components
sites = list(itertools.product(*[range(L) for L in Ls])); idx = {s: i for i, s in enumerate(sites)}

def shift(s, mu, sgn=1):
    t = list(s); t[mu] = (t[mu] + sgn) % Ls[mu]; return tuple(t)

def build(theta):
    """theta[mu][site] link phases. returns (Dbar, Dhat) as dense matrices on V*8."""
    Db = np.zeros((V * 8, V * 8), complex); Dh = np.zeros_like(Db)
    for s in sites:
        i = idx[s]
        for mu in range(nd):
            tgt = Db if mu < 4 else Dh
            f = shift(s, mu, 1); b = shift(s, mu, -1)
            tgt[i*8:(i+1)*8, idx[f]*8:(idx[f]+1)*8] += 0.5 * np.exp(1j * theta[mu][i]) * g[mu]
            tgt[i*8:(i+1)*8, idx[b]*8:(idx[b]+1)*8] -= 0.5 * np.exp(-1j * theta[mu][idx[b]]) * g[mu]
    return Db, Dh

def bg(kind, e=1.0):
    th = np.zeros((nd, V))
    twist = np.array([0.37, 0.59, 0.83, 1.07, 0.71, 1.13])   # constant twists remove zero modes
    for mu in range(nd):
        th[mu] += twist[mu]
    if kind == 'free':
        return th
    if kind == '4D':
        for mu in range(4):
            r = rng.normal(size=Ls[:4])
            for s in sites:
                th[mu][idx[s]] += e * r[s[:4]]
    if kind == 'generic':
        th += e * rng.normal(size=(nd, V))
    return th

G5 = np.kron(np.eye(V), g5s); I = np.eye(V * 8)
nrm = lambda M: np.abs(M).max()
def report(name, val, tol=1e-9, expect_zero=True):
    ok = (val < tol) if expect_zero else (val > 1e-3)
    print(f"  {name:66s} {val:9.2e}  {'OK' if ok else 'FAIL'}"); assert ok

Db0, Dh0 = build(bg('free')); D0 = Db0 + Dh0; S0 = np.linalg.inv(D0); R0 = S0 + G5 @ S0 @ G5
report("free: {Dbar0,Dhat0}=0", nrm(Db0 @ Dh0 + Dh0 @ Db0))
report("free: R0 = 2 Dhat0 (D0^2)^-1", nrm(R0 - 2 * Dh0 @ np.linalg.inv(D0 @ D0)))

for kind in ('4D', 'generic'):
    print(f"--- background: {kind}")
    Db, Dh = build(bg(kind)); D = Db + Dh; S = np.linalg.inv(D)
    report("{g5,Dbar}=0 and [g5,Dhat]=0", max(nrm(G5 @ Db + Db @ G5), nrm(G5 @ Dh - Dh @ G5)))
    report("{g5,D_A} = 2 g5 Dhat_A", nrm(G5 @ D + D @ G5 - 2 * G5 @ Dh))
    RA = S + G5 @ S @ G5
    report("R_A := g5{g5,S_A} = 2 g5 S_A g5 Dhat_A S_A", nrm(RA - 2 * G5 @ S @ G5 @ Dh @ S))
    report("[R_A,g5]=0", nrm(RA @ G5 - G5 @ RA))
    report("GW: {g5,D_A} = D_A g5 R_A D_A", nrm(G5 @ D + D @ G5 - D @ G5 @ RA @ D))
    gh = G5 @ (I - RA @ D)
    report("ghat5 = g5(1-R_A D_A) = -S_A g5 D_A", nrm(gh + S @ G5 @ D))
    report("ghat5^2 = 1,  D ghat5 = -g5 D", max(nrm(gh @ gh - I), nrm(D @ gh + G5 @ D)))
    Rc = 2 * Dh @ np.linalg.inv(D @ D)
    anti = nrm(Db @ Dh + Dh @ Db)
    if kind == '4D':
        report("{Dbar_A,Dhat}=0 (F_{bar hat}=0)", anti)
        report("R_A = 2 Dhat (Dbar_A^2+Dhat^2)^-1  (resolvent form)", nrm(RA - Rc))
    else:
        report("{Dbar_A,Dhat_A} != 0 (expected nonzero)", anti, expect_zero=False)
        report("R_A != 2 Dhat_A (D_A^2)^-1 (expected nonzero)", nrm(RA - Rc), expect_zero=False)
    # field-independent R0 does NOT satisfy GW for D_A
    M = G5 @ D + D @ G5 - D @ G5 @ R0 @ D
    report("GW defect M = {g5,D_A} - D_A g5 R0 D_A (expected nonzero)", nrm(M), expect_zero=False)
    report("M = D_A g5 (R_A-R0) D_A", nrm(M - D @ G5 @ (RA - R0) @ D))
    # Schwinger-Dyson equivalences, local parameter alpha depending on barred coordinates only
    al = rng.normal(size=Ls[:4]); A = np.kron(np.diag([al[s[:4]] for s in sites]), np.eye(8))
    lhs = np.trace(A @ (G5 @ D + D @ G5) @ S)            # = -<int alpha Ohat>
    rhs = np.trace(A @ G5 @ RA @ D)                      # GW "Jacobian" Tr[alpha g5 R_A D_A]
    report("Tr[a {g5,D}S] = Tr[a g5 R_A D]  (breaking op == GW Jacobian)", abs(lhs - rhs))
    print(f"    (value of that trace: {lhs:.4e}; finite matrices + doublers, so no anomaly content)")
    K = -S @ A @ G5 @ D; Kb = G5 @ A
    report("EOM symmetry K=-S a g5 D, Kbar=g5 a: Kbar D + D K = 0", nrm(Kb @ D + D @ K))
    report("  its Jacobian Tr K + Tr Kbar = 0", abs(np.trace(K) + np.trace(Kb)))
    # generic X: deformation = Schwinger-Dyson equation
    X = rng.normal(size=D.shape) + 1j * rng.normal(size=D.shape)
    report("SD: Tr[(D a X D) S] = Tr[a X D] for arbitrary X", abs(np.trace(D @ A @ X @ D @ S) - np.trace(A @ X @ D)) / abs(np.trace(A @ X @ D)))

print("--- scaling of the GW defect with field strength (4D background), expect ~ linear in e")
vals = []
rng = np.random.default_rng(11); base = None
for e in (0.02, 0.01, 0.005):
    rng = np.random.default_rng(11)
    Db, Dh = build(bg('4D', e)); D = Db + Dh
    M = G5 @ D + D @ G5 - D @ G5 @ R0 @ D
    V1 = D - D0
    M1 = -(V1 @ G5 @ R0 @ D0 + D0 @ G5 @ R0 @ V1)       # first-order formula (Vhat = 0)
    vals.append(nrm(M)); print(f"  e={e:6.3f}  |M|={nrm(M):.3e}  |M - M1|={nrm(M - M1):.3e}  (second order)")
assert abs(vals[0] / vals[1] - 2) < 0.1 and abs(vals[1] / vals[2] - 2) < 0.1
print("--- R0 is not gauge covariant")
om = np.kron(np.diag(np.exp(1j * rng.normal(size=V))), np.eye(8))
report("|Omega R0 Omega^+ - R0| (expected nonzero)", nrm(om @ R0 @ om.conj().T - R0), expect_zero=False)
print("ALL OPERATOR CHECKS PASSED")
