"""Field-independent, vector-covariant choices of R (referee's cases).  Run: python3 gw_variants.py
   S' = S_A^odd + R/2,   D' = S'^{-1},   S_A^odd = Dq (Dq^2 + dhat^2)^{-1}   (Dq = 2D operator with A)
   (a) R = 0            (b) R = c dhat-slash/mu^2 = 2 i rho khat-slash,  rho = c/(2 mu^2)
Part 1: operator algebra in a finite matrix model (ALGEBRA ONLY: no UV, no khat integral).
Part 2: free operator D'_0: closed form, poles (sympy).
Part 3: one-loop 2D integrals at fixed |khat| = m and q != 0, evaluated on a polar Gauss grid:
        vector and chiral vacuum polarisation of case (b) from W' = -Tr ln S' compared with the
        mass-spectrum formula  W'(m) = 2 W(m) - W(M1) - W(M2); Luscher Jacobian tr[g5 R D'] at O(A).
Part 4: the limits m -> 0+ and m -> infinity that the khat-measure lemma needs.
"""
import numpy as np, sympy as sp
ok = True
def chk(name, err, tol=1e-9, expect_zero=True):
    global ok
    good = (err < tol) if expect_zero else (err > 1e-3)
    ok &= bool(good)
    print(f"  [{'OK' if good else 'FAIL'}] {name}: {err:.2e}")

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
def Mroots(m, rho):
    s = np.sqrt(1 + 4 * rho**2 * m**4)
    return (s - 1) / (2 * rho * m), (s + 1) / (2 * rho * m), s

# ------------------------------------------------------------------ Part 1
print("Part 1: matrix model (algebra only)")
N = 10; m = 0.37; rho = 0.9
r = np.random.default_rng(3)
g5 = np.kron(np.kron(sz, np.eye(N)), I2); gh = np.kron(np.kron(sz, np.eye(N)), sx); one = np.eye(4 * N)
rnd = lambda: r.normal(size=(N, N)) + 1j * r.normal(size=(N, N))
Z = np.zeros((N, N))
Uq = np.linalg.qr(rnd())[0]; U = np.kron(np.kron(I2, Uq), I2)
for label, blocks in (("vector (Dq anti-Hermitian)", None), ("chiral coupling (Dq odd, not anti-Hermitian)", 1)):
    C = rnd(); B = -C.conj().T if blocks is None else rnd()
    Dq = np.kron(np.block([[Z, C], [B, Z]]), I2)
    D = Dq + 1j * m * gh; S = np.linalg.inv(D)
    Sodd = (S - g5 @ S @ g5) / 2
    X = np.linalg.inv(Dq @ Dq - m * m * one)
    print(f" {label}")
    chk("S^odd = Dq (Dq^2 - m^2)^{-1}", np.abs(Sodd - Dq @ X).max())
    # (a)
    Da = np.linalg.inv(Sodd)
    Dt = Dq - 1j * m * gh
    chk("(a) D' = D Dq^{-1} Dtilde = Dq - m^2 Dq^{-1},  Dtilde = Dq - i m ghat", np.abs(Da - D @ np.linalg.inv(Dq) @ Dt).max() + np.abs(Da - Dq + m * m * np.linalg.inv(Dq)).max(), 1e-7)
    chk("(a) {g5, D'} = 0 exactly", np.abs(g5 @ Da + Da @ g5).max(), 1e-8)
    chk("(a) det D' = (det D)^2 / det Dq", abs(np.linalg.det(Da) * np.linalg.det(Dq) / np.linalg.det(D)**2 - 1), 1e-7)
    # Weyl block of case (a) with ordinary projectors (ghat5 = g5): P_- D' P_+ = (Dq^2 - m^2)_{--} (Dq^{-1})_{-+}
    idx_p = np.where(np.real(np.diag(g5)) > 0)[0]; idx_m = np.where(np.real(np.diag(g5)) < 0)[0]
    blk = Da[np.ix_(idx_m, idx_p)]
    chk("(a) |det(P_- D' P_+)| = |det D_A| / |det C|^2  (C = Dq_{+-}; squares are the tau doubling): vector-like modulus x unregulated 2D Weyl ghost",
        abs(np.linalg.slogdet(blk)[1] - np.linalg.slogdet(D)[1] + 2 * np.linalg.slogdet(C)[1]), 1e-8)
    Dqu = U @ Dq @ U.conj().T; Su = np.linalg.inv(Dqu + 1j * m * gh)
    chk("(a) covariance D'[A^U] = U D'[A] U^dag", np.abs(np.linalg.inv((Su - g5 @ Su @ g5) / 2) - U @ Da @ U.conj().T).max(), 1e-7)
    # (b)
    R = 2j * rho * m * gh
    Sb = Sodd + R / 2; Db = np.linalg.inv(Sb)
    chk("(b) GW {g5,D'} = D' g5 R D' with R = 2 i rho m ghat (field independent, ultralocal)", np.abs(g5 @ Db + Db @ g5 - Db @ g5 @ R @ Db).max(), 1e-8)
    chk("(b) covariance D'[A^U] = U D'[A] U^dag", np.abs(np.linalg.inv((Su - g5 @ Su @ g5) / 2 + R / 2) - U @ Db @ U.conj().T).max(), 1e-7)
    Y = np.linalg.inv(Dq @ Dq @ X @ X - rho**2 * m**2 * one)
    chk("(b) D' = (Dq X + i rho m ghat)(Dq^2 X^2 - rho^2 m^2)^{-1}", np.abs(Db - (Dq @ X + 1j * rho * m * gh) @ Y).max(), 1e-7)
    M1, M2, s = Mroots(m, rho)
    lhs = np.linalg.slogdet(Db)[1]
    rhs = 2 * np.linalg.slogdet(D)[1] - 0.5 * np.linalg.slogdet(Dq @ Dq - M1**2 * one)[1] - 0.5 * np.linalg.slogdet(Dq @ Dq - M2**2 * one)[1] - 0.5 * 4 * N * np.log(rho**2 * m**2)
    chk("(b) ln|det D'| = 2 ln|det D(m)| - ln|det D(M1)| - ln|det D(M2)| + const,  D(M) = Dq + i M ghat", abs(lhs - rhs), 1e-8)
    gh5 = g5 @ (one - R @ Db)
    chk("(b) Luscher ghat5 = g5(1 - R D'): ghat5^2 = 1", np.abs(gh5 @ gh5 - one).max(), 1e-8)
    chk("(b) Phat_+ S' = S' P_-", np.abs((one + gh5) / 2 @ Sb - Sb @ (one - g5) / 2).max(), 1e-9)
    if blocks is None:
        chk("(b) D' is anti-Hermitian", np.abs(Db + Db.conj().T).max(), 1e-8)
        chk("(b) D' is NOT gamma5-Hermitian (unlike overlap)", np.abs(Db.conj().T - g5 @ Db @ g5).max(), expect_zero=False)

# ------------------------------------------------------------------ Part 2
print("Part 2: free operator")
pb2, mm, rh = sp.symbols('pb2 m rho', positive=True)      # pb2 = pbar^2
s_ = sp.sqrt(1 + 4 * rh**2 * mm**4); M1s = (s_ - 1) / (2 * rh * mm); M2s = (s_ + 1) / (2 * rh * mm)
den = pb2 + rh**2 * mm**2 * (pb2 + mm**2)**2
chk("pbar^2 + rho^2 m^2 p^4 = rho^2 m^2 (pbar^2 + M1^2)(pbar^2 + M2^2)", float(abs(sp.simplify(sp.expand(den - rh**2 * mm**2 * (pb2 + M1s**2) * (pb2 + M2s**2))))))
chk("M1 M2 = m^2", float(abs(sp.simplify(M1s * M2s - mm**2))))
chk("M2 - M1 = 1/(rho m)", float(abs(sp.simplify(M2s - M1s - 1 / (rh * mm)))))
# explicit 4x4 check of D'_0 = i (pbar-slash p^2 - rho khat-slash p^4)/(pbar^2 + rho^2 khat^2 p^4)
G1, G2, GH = np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx); G5 = np.kron(sz, I2)
p1, p2_, mv, rv = 0.3, -1.1, 0.6, 0.8
pbs = p1 * G1 + p2_ * G2; P2 = p1**2 + p2_**2 + mv**2; PB2 = p1**2 + p2_**2
Dp = np.linalg.inv(-1j * pbs / P2 + 1j * rv * mv * GH)
chk("D'_0 closed form", np.abs(Dp - 1j * (pbs * P2 - rv * mv * GH * P2**2) / (PB2 + rv**2 * mv**2 * P2**2)).max())
print("   => (a) rho=0: D'_0 = i pbar-slash p^2/pbar^2: pole at pbar=0 for khat != 0 (nonlocal, SLAC/Rebbi-like; propagator zero).")
print("   => (b): D'_0 analytic at real pbar, poles at pbar^2 = -M1^2, -M2^2; M1 ~ rho m^3 -> 0 as m -> 0 (range 1/M1 diverges);")
print("           |D'_0| -> 1/(rho m) at large pbar (bounded, like overlap).")

# ------------------------------------------------------------------ Part 3
print("Part 3: one-loop 2D integrals at fixed m, q != 0 (polar Gauss grid about -q/2)")
def grid(q, nr=700, nth=160, R0=2.0):
    t, w = np.polynomial.legendre.leggauss(nr); t = (t + 1) / 2; w = w / 2
    rr = R0 * t / (1 - t); jac = R0 / (1 - t)**2
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    Rg, Tg = np.meshgrid(rr, th, indexing='ij')
    W = (w * jac * rr)[:, None] * (2 * np.pi / nth) * np.ones_like(Tg) / (2 * np.pi)**2
    return (Rg * np.cos(Tg) - q[0] / 2).ravel(), (Rg * np.sin(Tg) - q[1] / 2).ravel(), W.ravel()
E4 = np.eye(4)[None]
sl = lambda a, b: a[:, None, None] * G1[None] + b[:, None, None] * G2[None]
def SM(a, b, M):          # BMHV propagator at |khat| = M
    return -1j * (sl(a, b) + M * GH[None]) / (a * a + b * b + M * M)[:, None, None]
def Dprime0(a, b, m, rho):
    return np.linalg.inv(-1j * sl(a, b) / (a * a + b * b + m * m)[:, None, None] + 1j * rho * m * GH[None])
oddp = lambda Mx: (Mx - G5[None] @ Mx @ G5[None]) / 2
trn = lambda Mx: np.trace(Mx, axis1=1, axis2=2) / 2
PP = (np.eye(4) + G5) / 2
def Pi_b(q, m, rho, vert, chunk=40000, **kw):
    """returns (lhs, rhs): int of (2T'-U') from W' = -Tr ln S', and int of 2B_m - B_M1 - B_M2."""
    A_, B_, W_ = grid(q, **kw)
    M1, M2, _ = Mroots(m, rho)
    lhs = np.zeros((2, 2), complex); rhs = np.zeros((2, 2), complex)
    for c0 in range(0, len(W_), chunk):
        a, b, W = A_[c0:c0 + chunk], B_[c0:c0 + chunk], W_[c0:c0 + chunk]; aq, bq = a + q[0], b + q[1]
        S0, SQ = SM(a, b, m), SM(aq, bq, m); D0, DQ = Dprime0(a, b, m, rho), Dprime0(aq, bq, m, rho)
        for i in range(2):
            for j in range(2):
                Vi, Vj = vert[i][None], vert[j][None]
                T = trn(D0 @ oddp(S0 @ Vi @ SQ @ Vj @ S0)); Uu = trn(D0 @ oddp(S0 @ Vi @ SQ) @ DQ @ oddp(SQ @ Vj @ S0))
                lhs[i, j] += np.sum(W * (2 * T - Uu))
                Bm = lambda M: trn(Vi @ SM(a, b, M) @ Vj @ SM(aq, bq, M))
                rhs[i, j] += np.sum(W * (2 * Bm(m) - Bm(M1) - Bm(M2)))
    return lhs, rhs
def h(M, Q2):
    x, w = np.polynomial.legendre.leggauss(400); x = (x + 1) / 2; w = w / 2
    return np.sum(w * M * M / (M * M + x * (1 - x) * Q2))
q = (0.7, -0.4); Q2 = q[0]**2 + q[1]**2; Tt = np.eye(2) - np.outer(q, q) / Q2
vV = [G1, G2]; vC = [G1 @ PP, G2 @ PP]
for (m_, rho_) in ((0.7, 1.0), (1.5, 1.0), (0.5, 0.3)):
    M1, M2, s = Mroots(m_, rho_)
    lhs, rhs = Pi_b(q, m_, rho_, vV)
    chk(f"vector (b), m={m_}, rho={rho_}: int(2T'-U') = int(2B_m - B_M1 - B_M2)", np.abs(lhs - rhs).max(), 2e-6)
    closed = -(1 / np.pi) * Tt * (h(M1, Q2) + h(M2, Q2) - 2 * h(m_, Q2))
    chk(f"   = -(1/pi) T [h(M1)+h(M2)-2h(m)]  (transverse at every m; Pi = -e^2 x this)", np.abs(lhs - closed).max(), 2e-6)
    lhs, rhs = Pi_b(q, m_, rho_, vC)
    chk(f"chiral (b), m={m_}, rho={rho_}: int(2T'-U') = int(2B_m - B_M1 - B_M2)", np.abs(lhs - rhs).max(), 2e-6)
    chk(f"   chiral trace vanishes at fixed m (a = 0 structure)", abs(np.trace(lhs)), 2e-6)
    # Luscher Jacobian density at O(A): A'_nu/(i e) = int tr[g5 R D'_0(k) odd(S0(k) g^nu S0(k-q)) D'_0(k-q)]
    a_, b_, W = grid((-q[0], -q[1])); am, bm = a_ - q[0], b_ - q[1]
    Rm = 2j * rho_ * m_ * GH[None]
    jac = np.array([np.sum(W * trn(G5[None] @ Rm @ Dprime0(a_, b_, m_, rho_) @ oddp(SM(a_, b_, m_) @ v[None] @ SM(am, bm, m_)) @ Dprime0(am, bm, m_, rho_))) for v in vV])
    expect = (1 / np.pi) * np.array([-q[1], q[0]]) * (h(M2, Q2) - h(M1, Q2)) / s      # (1/pi) eps^{mu nu} q_mu [h(M2)-h(M1)]/s
    chk(f"Jacobian (b), m={m_}, rho={rho_}: tr[g5 R D'](q)|_O(A) = (e/pi) F12(q) [h(M2)-h(M1)]/sqrt(1+4 rho^2 m^4)", np.abs(jac - expect).max(), 2e-6)

# ------------------------------------------------------------------ Part 4
print("Part 4: limits needed by the lemma (closed forms verified in Part 3), q^2 = 1, rho = 1")
print("   m        Pi_V'(m)/[(e^2/pi) T]   Jacobian/[(e/pi) F12]   case (a) rho=0: Pi/[(e^2/pi)T] = 1 - 2h(m)")
rows = []
for m_ in (1e-4, 1e-3, 1e-2, 1e-1, 1, 10, 1e2, 1e3):
    M1, M2, s = Mroots(m_, 1.0)
    gv = h(M1, 1.0) + h(M2, 1.0) - 2 * h(m_, 1.0); gj = (h(M2, 1.0) - h(M1, 1.0)) / s; ga = 1 - 2 * h(m_, 1.0)
    rows.append((gv, gj, ga)); print(f"   {m_:<8g} {gv:+.6f}               {gj:+.6f}               {ga:+.6f}")
chk("(b) vector: g(0+) = 1, g(inf) = 0  =>  DR value g(0)-g(inf) = Pi_V (c, mu independent)", abs(rows[0][0] - 1) + abs(rows[-1][0]), 2e-2)
chk("(b) Jacobian: g(0+) = 1, g(inf) = 0  =>  A' = +(e/pi) F12, d<j5> = -(e/pi) F12", abs(rows[0][1] - 1) + abs(rows[-1][1]), 2e-2)
chk("(a) vector: g(0+) = +1, g(inf) = -1  =>  DR value = 2 Pi_V", abs(rows[0][2] - 1) + abs(rows[-1][2] + 1), 2e-2)
# chiral (b): limits directly from the fixed-m integral (no closed form assumed)
JR0 = -(1 / (4 * np.pi)) * np.outer([q[0] - 1j * (q[1]), q[1] - 1j * (-q[0])], [q[0] - 1j * (q[1]), q[1] - 1j * (-q[0])]) / Q2   # Pi_JR(a=0,s=-1)/e^2
for m_, target, nm in ((0.02, JR0, "g(0+) = Pi_std (a = 0)"), (40.0, 0 * JR0, "g(inf) = 0")):
    lhs, rhs = Pi_b(q, m_, 1.0, vC, nr=1600, nth=320, R0=1.0)
    val = -(rhs + rhs.T) / 2            # Pi/e^2, symmetrised (the JR odd part is symmetric)
    alt = -(rhs.conj() + rhs.conj().T) / 2
    err = min(np.abs(val - target).max(), np.abs(alt - target).max())   # routing sign of the i*eps part
    chk(f"chiral (b), m={m_}: {nm}", err, 5e-3)
print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
