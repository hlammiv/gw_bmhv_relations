"""Finite-matrix checks of the GW structure in 2D BMHV (Track A, Secs. 2, 4, 6).  Run: python3 check_gw_2d.py

(I)  Free fermion, explicit Clifford algebra in 2 + nhat dimensions (nhat = 2, 4), gamma5 = -i g1 g2.
(II) Gauged "matrix model": the 2D covariant Dirac operator Dbar-slash is replaced by a random
     anti-Hermitian N-dim matrix Dq with {gamma5, Dq} = 0 (the only properties used in the note),
     and hat-dslash by i*m*ghat with [gamma5, ghat] = 0, {ghat, Dq} = 0, ghat^2 = 1  (m = |khat|).
     D_A = Dq + i m ghat.  ALGEBRA ONLY: this is a massive Dirac operator on a finite space; it cannot see
     the UV, the khat integral or an anomaly (Tr[g5 R_A D_A] = 0 is just Tr g5 = 0 here).
"""
import numpy as np
rng = np.random.default_rng(7)
ok = True
def chk(name, err, expect_zero=True, tol=1e-9):
    global ok
    good = (err < tol) if expect_zero else (err > 1e-3)
    ok &= good
    print(f"  [{'OK' if good else 'FAIL'}] {name}: {'max|residual|' if expect_zero else 'violation'} = {err:.2e}")

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex); I2 = np.eye(2, dtype=complex)
def clifford(n):
    m = n // 2; gs = []
    for k in range(m):
        for s in (sx, sy):
            ops = [sz] * k + [s] + [I2] * (m - k - 1); g = ops[0]
            for o in ops[1:]: g = np.kron(g, o)
            gs.append(g)
    return gs

print("(I) free fermion, d = 2 + nhat")
for nhat in (2, 4):
    g = clifford(2 + nhat); dim = g[0].shape[0]; one = np.eye(dim)
    g5 = -1j * g[0] @ g[1]
    errs = np.zeros(8)
    for _ in range(100):
        p = rng.normal(size=2 + nhat); p2 = p @ p
        pbar = p[0] * g[0] + p[1] * g[1]; phat = sum(p[i] * g[i] for i in range(2, 2 + nhat))
        D = 1j * (pbar + phat); S = np.linalg.inv(D); R = -2j * phat / p2
        gh5 = g5 @ (one - R @ D); Schi = -1j * pbar / p2
        e = [np.abs(g5 @ g[0] + g[0] @ g5).max() + np.abs(g5 @ g[2] - g[2] @ g5).max(),
             np.abs(g5 @ D + D @ g5 - D @ g5 @ R @ D).max(),
             np.abs(gh5 @ gh5 - one).max(), np.abs(gh5 - gh5.conj().T).max(),
             np.abs(D @ gh5 + g5 @ D).max(),
             np.abs(S - Schi - R / 2).max() + np.abs(g5 @ Schi + Schi @ g5).max(),
             np.abs(R @ g5 - g5 @ R).max(),
             np.abs(gh5 + S @ g5 @ D).max()]
        errs = np.maximum(errs, e)
    for nm, er in zip(["BMHV algebra", "{g5,D} = D g5 R D", "ghat5^2 = 1", "ghat5 hermitian", "D ghat5 = -g5 D",
                       "S = S_chi + R/2, {g5,S_chi}=0", "[R,g5]=0", "ghat5 = -S g5 D"], errs):
        chk(f"nhat={nhat}: {nm}", er)

print("(II) gauged matrix model  D_A = Dq + i m ghat   (algebra only)")
N = 12
def model(seed, m):
    r = np.random.default_rng(seed)
    C = r.normal(size=(N, N)) + 1j * r.normal(size=(N, N))
    # chirality basis: gamma5 = s3 x 1_tau x 1_N ; Dq = [[0, C],[-C^dag, 0]] x 1_tau ; ghat = s3 x s1 x 1_N
    Z = np.zeros((N, N))
    Dq2 = np.block([[Z, C], [-C.conj().T, Z]])                    # acts on (chirality) x N
    # ordering: chirality (2) x N  then tau (2) :  X -> kron over tau placed last
    Dq = np.kron(Dq2, np.eye(2))
    g5 = np.kron(np.kron(sz, np.eye(N)), np.eye(2))
    gh = np.kron(np.kron(sz, np.eye(N)), sx)
    return Dq, g5, gh, Dq + 1j * m * gh
m = 0.37
Dq, g5, gh, DA = model(1, m); one = np.eye(DA.shape[0])
SA = np.linalg.inv(DA)
chk("{g5,Dq}=0, [g5,ghat]=0, {ghat,Dq}=0", np.abs(g5 @ Dq + Dq @ g5).max() + np.abs(g5 @ gh - gh @ g5).max() + np.abs(gh @ Dq + Dq @ gh).max())
den = np.linalg.inv(Dq @ Dq - m * m * one)
chk("S_A = (Dq + i m ghat)(Dq^2 - m^2)^{-1}", np.abs(SA - (Dq + 1j * m * gh) @ den).max())
RA = g5 @ (g5 @ SA + SA @ g5)
chk("R_A = g5{g5,S_A} = 2 i m ghat (Dq^2 - m^2)^{-1}", np.abs(RA - 2j * m * gh @ den).max())
chk("[R_A, g5] = 0", np.abs(RA @ g5 - g5 @ RA).max())
chk("GW: {g5,D_A} = D_A g5 R_A D_A", np.abs(g5 @ DA + DA @ g5 - DA @ g5 @ RA @ DA).max())
gh5 = g5 @ (one - RA @ DA)
chk("ghat5 = -S_A g5 D_A", np.abs(gh5 + SA @ g5 @ DA).max())
chk("ghat5^2 = 1", np.abs(gh5 @ gh5 - one).max())
chk("D_A ghat5 = -g5 D_A", np.abs(DA @ gh5 + g5 @ DA).max())
Pp, Pm = (one + g5) / 2, (one - g5) / 2; Php, Phm = (one + gh5) / 2, (one - gh5) / 2
chk("Phat_+ S_A = S_A P_-,  Phat_- S_A = S_A P_+", np.abs(Php @ SA - SA @ Pm).max() + np.abs(Phm @ SA - SA @ Pp).max())
chk("tautology: g5 R_A D_A = S_A {g5, D_A} as operators (Jacobian density = breaking-operator vev)",
    np.abs(g5 @ RA @ DA - SA @ (g5 @ DA + DA @ g5)).max())
X = g5 @ RA @ DA - 2 * m * m * g5 @ np.linalg.inv(m * m * one - Dq @ Dq)
chk("Fujikawa form: g5 R_A D_A = 2 m^2 g5 (m^2 - Dq^2)^{-1} + X,  X odd in ghat (ghat X ghat = -X, drops out of the khat integral)",
    np.abs(X + gh @ X @ gh).max())
chk("Tr[g5 R_A D_A] = 2 Tr g5 = 0 (global Jacobian vanishes, no zero modes)", abs(np.trace(g5 @ RA @ DA)))
# Weyl determinant in the GW form: |det(u^dag D_A v)|^2 = |det D_A|, u: basis of P_- space, v: basis of Phat_+ space
def onb(Pr):
    U, s, _ = np.linalg.svd(Pr); return U[:, s > 0.5]
u, v = onb(Pm), onb(Php)
chk("rank Phat_+ = rank P_-", abs(u.shape[1] - v.shape[1]))
Mw = u.conj().T @ DA @ v
chk("|det(P_- D_A Phat_+)|^2 = |det D_A|  (modulus = sqrt of vector-like determinant)",
    abs(abs(np.linalg.det(Mw))**2 / abs(np.linalg.det(DA)) - 1))
# (Tests with a 'field-independent R0' were removed after refereeing: they restated the proposition.
#  Covariant field-independent choices of R are analysed in gw_variants.py.)
print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
