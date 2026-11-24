"""Track B, Sec. 6 and 8: mode decomposition (BMHV fermion in a 4D background = tower of massive 4D fermions),
relation to the Pauli-Villars GW operator with LOCAL R = 2/m, blocking onto 4D fields, and R-insertions.

Finite-matrix realisation as in check_operator_identities.py (naive lattice derivative, algebra only).
"""
import numpy as np, itertools, sympy as sp
from scipy.linalg import expm
from mpmath import mp, mpf, quad, gamma as G, pi as PI
from bmhv import Alg

rng = np.random.default_rng(21); alg = Alg(2); g, g5s = alg.g, alg.g5
nrm = lambda M: np.abs(M).max()
def ok(name, val, tol=1e-9, zero=True):
    good = val < tol if zero else val > 1e-3
    print(f"  {name:74s} {val:9.2e}  {'OK' if good else 'FAIL'}"); assert good

# ---------- (i) one hat-momentum mode on a 4D lattice ----------
print("(i) single mode phat = m*nhat on a 3^4 lattice with random U(1) links")
L = 3; sites = list(itertools.product(range(L), repeat=4)); idx = {s: i for i, s in enumerate(sites)}; V = len(sites)
th = 0.4 * rng.normal(size=(4, V)) + np.array([0.37, 0.59, 0.83, 1.07])[:, None]
Db = np.zeros((V * 8, V * 8), complex)
for s in sites:
    i = idx[s]
    for mu in range(4):
        f = list(s); f[mu] = (f[mu] + 1) % L; f = idx[tuple(f)]; b = list(s); b[mu] = (b[mu] - 1) % L; b = idx[tuple(b)]
        Db[i*8:(i+1)*8, f*8:(f+1)*8] += 0.5 * np.exp(1j * th[mu][i]) * g[mu]
        Db[i*8:(i+1)*8, b*8:(b+1)*8] -= 0.5 * np.exp(-1j * th[mu][b]) * g[mu]
G5 = np.kron(np.eye(V), g5s); I = np.eye(V * 8)
nh = np.array([0.6, 0.8]); Gam = np.kron(np.eye(V), alg.hat(nh))        # Gamma = nhat.ghat, Gamma^2=1
al = np.diag(np.repeat(rng.normal(size=V), 8))                           # local parameter alpha(x)
ok("Dbar anti-Hermitian, {g5,Dbar}=0, {Gamma,Dbar}=0, [Gamma,g5]=0",
   max(nrm(Db + Db.conj().T), nrm(G5 @ Db + Db @ G5), nrm(Gam @ Db + Db @ Gam), nrm(Gam @ G5 - G5 @ Gam)))
for m in (0.3, 2.0, 50.0):
    D = Db + 1j * m * Gam; S = np.linalg.inv(D); RA = S + G5 @ S @ G5
    res = np.linalg.inv(m * m * I - Db @ Db)
    ok(f"m={m}: D^2 = Dbar^2 - m^2 and R_A = -2 i m Gamma (m^2 - Dbar^2)^-1", max(nrm(D @ D - Db @ Db + m * m * I), nrm(RA + 2j * m * Gam @ res)))
    U = np.kron(np.eye(V), expm(-1j * np.pi / 4 * alg.hat(nh)))
    ok(f"m={m}: U (Dbar + i m Gamma) U = Dbar + m,  U = exp(-i pi Gamma/4), [U,g5]=0", max(nrm(U @ D @ U - Db - m * I), nrm(U @ G5 - G5 @ U)))
    DPV = m * Db @ np.linalg.inv(Db + m * I)
    ok(f"m={m}: PV operator D_PV = m Dbar/(Dbar+m): {{g5,D_PV}} = (2/m) D_PV g5 D_PV", nrm(G5 @ DPV + DPV @ G5 - (2 / m) * DPV @ G5 @ DPV))
    jac_bmhv = np.trace(al @ G5 @ RA @ D)
    jac_pv = -(2 / m) * np.trace(al @ G5 @ DPV) + 2 * np.trace(al @ G5)
    fm = 2 * np.trace(al @ G5 @ (m * m * res))
    ok(f"m={m}: Tr[a g5 R_A D] = 2Tr[a g5 m^2/(m^2-Dbar^2)] = PV-Luescher Jacobian", max(abs(jac_bmhv - fm), abs(jac_pv - fm)))
    sgn, ld = np.linalg.slogdet(D); sgn2, ld2 = np.linalg.slogdet(Db + m * I)
    ok(f"m={m}: log|det(Dbar + i m Gamma)| = log|det(Dbar + m)|", abs(ld - ld2) / abs(ld2))
    print(f"      spectral norm ||R_A|| = {np.linalg.norm(RA, 2):.4f}   (bound 2m/(lambda_min^2+m^2); 2/m = {2/m:.4f})")

# ---------- (ii) Ginsparg-Wilson blocking of the (4+2)-dim field onto a 4-dim field ----------
print("(ii) blocking onto 4D fields: D_eff^-1 = 1/alpha + B S_A B^+,  B = restriction to xhat = 0")
Ls = (3, 3, 3, 3, 2, 1); nd = 6; sites6 = list(itertools.product(*[range(l) for l in Ls])); idx6 = {s: i for i, s in enumerate(sites6)}; V6 = len(sites6)
def build6(theta):
    D = np.zeros((V6 * 8, V6 * 8), complex)
    for s in sites6:
        i = idx6[s]
        for mu in range(nd):
            f = list(s); f[mu] = (f[mu] + 1) % Ls[mu]; f = idx6[tuple(f)]; b = list(s); b[mu] = (b[mu] - 1) % Ls[mu]; b = idx6[tuple(b)]
            D[i*8:(i+1)*8, f*8:(f+1)*8] += 0.5 * np.exp(1j * theta[mu][i]) * g[mu]
            D[i*8:(i+1)*8, b*8:(b+1)*8] -= 0.5 * np.exp(-1j * theta[mu][b]) * g[mu]
    return D
tw = np.array([0.37, 0.59, 0.83, 1.07, 0.71, 0.0])     # hat momenta: +-sin(0.71) in direction 5, 0 in direction 6 (symmetric set)
r4 = 0.5 * rng.normal(size=(4,) + Ls[:4])
th4 = np.zeros((nd, V6)) + tw[:, None]
for s in sites6:
    for mu in range(4):
        th4[mu][idx6[s]] += r4[mu][s[:4]]
thg = th4 + 0.5 * rng.normal(size=(nd, V6))
rows = [idx6[s] * 8 + c for s in sites6 if s[4] == 0 and s[5] == 0 for c in range(8)]
B = np.zeros((len(rows), V6 * 8)); B[np.arange(len(rows)), rows] = 1
G5b = np.kron(np.eye(len(rows) // 8), g5s); alpha_blk = 3.0
for name, thx in (("4D background", th4), ("generic background", thg)):
    S = np.linalg.inv(build6(thx)); G4 = B @ S @ B.T
    Deff = np.linalg.inv(np.eye(len(rows)) / alpha_blk + G4)
    val = nrm(G5b @ G4 + G4 @ G5b)
    if name.startswith("4D"):
        ok(f"{name}: {{g5, B S_A B^+}} = 0 (evanescent R invisible to 4D fields)", val)
        ok(f"{name}: {{g5,D_eff}} = (2/alpha) D_eff g5 D_eff  (R = 2/alpha from the kernel only)", nrm(G5b @ Deff + Deff @ G5b - (2 / alpha_blk) * Deff @ G5b @ Deff))
    else:
        ok(f"{name}: {{g5, B S_A B^+}} != 0 (expected nonzero)", val, zero=False)

# ---------- (iii) continuum: blocked free propagator ----------
print("(iii) continuum: int dmu_eps(phat) 1/(pbar^2+phat^2) = (4pi)^eps Gamma(1+eps) (pbar^2)^(-1-eps)")
mp.dps = 20
for eps, pb2 in ((mpf("-0.4"), mpf("1.9")), (mpf("-0.7"), mpf("0.6"))):   # convergent for -1 < eps < 0, continued to eps>0
    direct = (4 * PI) ** eps / G(-eps) * quad(lambda t: mp.exp(-eps * t) / (pb2 + mp.exp(t)), [-60, -10, 0, 10, 60, 200])
    exact = (4 * PI) ** eps * G(1 + eps) * pb2 ** (-1 - eps)
    print(f"    eps={float(eps)}: direct {float(direct):.10f}  exact {float(exact):.10f}"); assert abs(direct / exact - 1) < 1e-8
print("    => blocked 4D propagator = -i pbar-slash (pbar^2)^(-1-eps) x const: anticommutes with g5, R_eff = 0.")

# ---------- (iv) R-insertions at one loop: vacuum polarisation ----------
print("(iv) R-insertions in the vacuum polarisation (S = S_chi + R/2)")
for n in (2, 4):
    a2 = Alg(n); p = rng.normal(size=4 + n); kk = rng.normal(size=4); ph = a2.hat(p[4:]); ph2 = p[4:] @ p[4:]
    w1 = max(abs(a2.tr4(a2.g[m] @ ph @ a2.g[nn] @ ph) + 4 * ph2 * (m == nn)) for m in range(4) for nn in range(4))
    w2 = max(abs(a2.tr4(a2.g[m] @ ph @ a2.g[nn] @ a2.bar(kk))) for m in range(4) for nn in range(4))
    ok(f"n={n}: tr[gbar^mu phat gbar^nu phat] = -4 phat^2 delta^(mu nu); single-R terms vanish", max(w1, w2), 1e-12)
eps, e, k2, x = sp.symbols('epsilon e k2 x', positive=True); d = 4 - 2 * eps; n = -2 * eps; Dl = x * (1 - x) * k2
tad12 = sp.gamma(1 + d / 2) * sp.gamma(1 - d / 2) / ((4 * sp.pi) ** (d / 2) * sp.gamma(d / 2) * sp.gamma(2)) * Dl ** (d / 2 - 1)
PiRR = sp.integrate(sp.limit(sp.simplify(4 * e ** 2 * (n / d) * tad12), eps, 0), (x, 0, 1))
print("    Pi_RR^{mu nu} = 4 e^2 delta^{mu nu} int phat^2/(p^2 (p+k)^2) ->", sp.simplify(PiRR), "* delta^{mu nu}")
assert sp.simplify(PiRR - e ** 2 * k2 / (24 * sp.pi ** 2)) == 0
print("    local, finite, non-transverse: it is the 'rational term' that restores the vector WI of the S_chi-only loop.")
print("ALL BLOCKING / PV CHECKS PASSED")
