"""Referee J11, part 4: CFV 2205.10381 P-odd counterterm, pure trace algebra (no fields, no metric).

Triangulates the eps line of (LctA2) against CFV's own tables:
  (i)   coefficient tensors xi^4_{[gh]l} (eps A A dA) and xi^5_{[ghlm]} (eps A A A A) read off from (LctA2) line 1;
  (ii)  the same from CFV's parametrisations (l.781-791) with Table tab:CTDRresults values (xi4 = 1/6, xi5 = i/72);
  (iii) the value of xi4 forced by the master equation C^1_{a(bc)} + xi4_{[ab]c} + xi4_{[ac]b} = 0
        (Table hatcoeff l.645; ctvar l.591), with C^1 from (coeffFINAL) (= the A21 bilinear terms);
  (iv)  CFV's own (solpodd) xi4 = c1_LLR/2 with Table c1_LLR = -1/6.
Representations satisfy (georgi) exactly (T_L = U T_R U^dagger), so the anomaly part drops out.
The xi5 parametrisation is parsed (as text, nothing executed) from the paper's TeX source.
"""
import itertools, re, sys
import numpy as np

rng = np.random.default_rng(5)
TEX = "/home/hlamm/Desktop/Ideas/contin_gw/papers/2205.10381_Cornella/src/paper.tex"


def su3():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return l / 2


def randU(n):
    Q, _ = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return Q


def models():
    T = su3(); U = randU(3)
    yield "su(3) fund, T_L = U T_R U^+", T, np.array([U @ t @ U.conj().T for t in T])
    T4 = np.zeros((9, 4, 4), complex); T4[:8, :3, :3] = su3(); T4[8] = np.diag([1, 1, 1, -3]) / np.sqrt(24)
    U = randU(4)
    yield "su(3)+u(1) on C^4, T_L = U T_R U^+", T4, np.array([U @ t @ U.conj().T for t in T4])
    U = randU(3)
    yield "su(3), R = fund, L = U(antifund)U^+  [georgi VIOLATED: (iii) not expected to close]", T, np.array([U @ (-t.conj()) @ U.conj().T for t in T])


def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


# ---- parse xi5 parametrisation from TeX (lines with \ct{5}{abcd} ... up to \ct{6}{abcd})
src = open(TEX).read().split("\n")
start = next(i for i, l in enumerate(src) if l.startswith("\\ct{5}{abcd}"))
stop = next(i for i, l in enumerate(src) if l.startswith("\\ct{6}{abcd}"))
blk = " ".join(src[start:stop])
parts = re.split(r"\\ctcoeff\{5\}\{(LRLR|LLLR)\}", blk)
xi5_terms = {}
for lab, body in zip(parts[1::2], parts[2::2]):
    toks = re.findall(r"([+-])\s*T\^\{(\w{4})\}_\{(\w{4})\}", " + " + body.replace("\\left(", "").strip())
    xi5_terms[lab] = [(1 if s == "+" else -1, idx, ch) for s, idx, ch in toks]
    print(f"parsed xi5_{lab}: {len(xi5_terms[lab])} trace terms")


def Ttr(TX, idx_vals, chis):
    M = np.eye(TX["L"].shape[1], dtype=complex)
    for a, X in zip(idx_vals, chis):
        M = M @ TX[X][a]
    return np.trace(M)


ok = True
for name, TR, TL in models():
    n = len(TR); TX = {"L": TL, "R": TR}
    TV = (TR + TL) / 2; TA = (TR - TL) / 2
    print("==", name)
    # ---------- (i) from LctA2 line 1 (1/16pi^2 stripped):
    # 8/3 eps^{mnab} tr(d_m V_n {V_a, A_b}) = 8/3 eps^{abmn} A_g a A_h b d_m A_l n tr(T_V^l {T_V^g, T_A^h})  [eps^{mnab}=eps^{abmn}]
    xi4_L = np.zeros((n, n, n), complex)
    for g, h, l in itertools.product(range(n), repeat=3):
        xi4_L[g, h, l] = 8 / 3 * np.trace(TV[l] @ (TV[g] @ TA[h] + TA[h] @ TV[g]))
    xi4_L = (xi4_L - xi4_L.transpose(1, 0, 2)) / 2
    # quartic: 4i eps tr(V V V A) + 4i/3 eps tr(V A A A) -> coefficient of eps A_g A_h A_l A_m, fully antisymmetrised
    xi5_L = np.zeros((n,) * 4, complex)
    for g, h, l, m in itertools.product(range(n), repeat=4):
        xi5_L[g, h, l, m] = 4j * np.trace(TV[g] @ TV[h] @ TV[l] @ TA[m]) + 4j / 3 * np.trace(TV[g] @ TA[h] @ TA[l] @ TA[m])

    def asym4(X):
        Y = np.zeros_like(X)
        for p in itertools.permutations(range(4)):
            Y += perm_sign(p) * X.transpose(p)
        return Y / 24
    xi5_L = asym4(xi5_L)

    # ---------- (ii) CFV parametrisations, unit coefficients
    P4 = np.zeros((n, n, n), complex)
    for a, b, c in itertools.product(range(n), repeat=3):
        t = lambda i, j, k, ch: Ttr(TX, (i, j, k), ch)
        P4[a, b, c] = (t(a, b, c, "LRL") + t(a, b, c, "LRR") - t(a, b, c, "RLL") - t(a, b, c, "RLR")
                       - t(b, a, c, "LRL") - t(b, a, c, "LRR") + t(b, a, c, "RLL") + t(b, a, c, "RLR"))
    P5 = {}
    for lab, terms in xi5_terms.items():
        Z = np.zeros((n,) * 4, complex)
        for a, b, c, d in itertools.product(range(n), repeat=4):
            val = {"a": a, "b": b, "c": c, "d": d}
            Z[a, b, c, d] = sum(s * Ttr(TX, [val[ch] for ch in idx], chis) for s, idx, chis in terms)
        P5[lab] = asym4(Z)

    # remove the IBP-ambiguous totally antisymmetric part of the xi4 tensors before comparing
    def proj4(X):
        tot = np.zeros_like(X)
        for p in itertools.permutations(range(3)):
            tot += perm_sign(p) * X.transpose(p)
        return X - tot / 6
    A4L, A4P = proj4(xi4_L).reshape(-1), proj4(P4).reshape(-1)
    k4 = np.vdot(A4P, A4L) / np.vdot(A4P, A4P)
    r4 = np.linalg.norm(A4L - k4 * A4P) / np.linalg.norm(A4L)
    print(f"   (i)/(ii)  LctA2 line 1, eps A A dA part  = xi4 x [CFV param]: xi4 = {k4:.10f}  (residual {r4:.1e})")
    B = np.array([P5["LLLR"].reshape(-1), P5["LRLR"].reshape(-1)]).T
    k5, *_ = np.linalg.lstsq(B, xi5_L.reshape(-1), rcond=None)
    r5 = np.linalg.norm(B @ k5 - xi5_L.reshape(-1)) / np.linalg.norm(xi5_L)
    print(f"   (i)/(ii)  LctA2 line 1, eps A^4 part: xi5_LLLR = {k5[0]:.10f}, xi5_LRLR = {k5[1]:.10f}  (residual {r5:.1e})")
    print("             Table tab:CTDRresults: xi4 = 1/6 = 0.1666666667, xi5 = i/72 = 0.0138888889i")

    # ---------- (iii) master equation for C^1
    C1 = np.zeros((n, n, n), complex)
    for p, a, b in itertools.product(range(n), repeat=3):
        C1[p, a, b] = np.trace(TA[p] @ (4 * (TV[a] @ TV[b] + TA[a] @ TA[b] / 3)))
    C1s = (C1 + C1.transpose(0, 2, 1)) / 2
    hat = lambda X: X + X.transpose(0, 2, 1)    # xi_{[ab]c} + xi_{[ac]b}  (X antisym in first two)
    H = hat(P4 / 1.0)
    kM = -np.vdot(H.reshape(-1), C1s.reshape(-1)) / np.vdot(H.reshape(-1), H.reshape(-1))
    rM = np.linalg.norm(C1s + kM * H) / np.linalg.norm(C1s)
    print(f"   (iii) master eq. C^1 + hat c^1(xi4) = 0 with C^1 from (coeffFINAL): xi4 = {kM:.10f} (residual {rM:.1e})")
    HL = hat(xi4_L)
    print(f"         LctA2 line 1 inserted:  |C^1 + hat c^1| / |C^1| = {np.linalg.norm(C1s + HL)/np.linalg.norm(C1s):.3f};"
          f"  with LctA2/2: {np.linalg.norm(C1s + HL/2)/np.linalg.norm(C1s):.1e}")
    # ---------- (iv) parametrisation of C^1 (eq. genparC): fit c1_LLL, c1_RLL, c1_LLR
    basis = []
    for lab in ("LLL", "RLL", "LLR"):
        Z = np.zeros((n, n, n), complex)
        for a, b, c in itertools.product(range(n), repeat=3):
            t = lambda i, j, k, ch: Ttr(TX, (i, j, k), ch)
            if lab == "LLL":
                Z[a, b, c] = t(a, b, c, "LLL") + t(a, c, b, "LLL") - t(a, b, c, "RRR") - t(a, c, b, "RRR")
            elif lab == "RLL":
                Z[a, b, c] = t(a, b, c, "RLL") + t(a, c, b, "RLL") - t(a, b, c, "LRR") - t(a, c, b, "LRR")
            else:
                Z[a, b, c] = (t(a, b, c, "LLR") + t(a, c, b, "LRL") - t(a, b, c, "RRL") - t(a, c, b, "RLR")
                              + t(a, b, c, "LRL") + t(a, c, b, "LLR") - t(a, b, c, "RLR") - t(a, c, b, "RRL"))
        basis.append(Z.reshape(-1))
    Bm = np.array(basis).T
    cc, *_ = np.linalg.lstsq(Bm, C1s.reshape(-1), rcond=None)
    rc = np.linalg.norm(Bm @ cc - C1s.reshape(-1)) / np.linalg.norm(C1s)
    print(f"   (iv) C^1 = sum c1_X [genparC]: fitted (c1_LLL, c1_RLL, c1_LLR) = {np.round(cc, 10)} (residual {rc:.1e});"
          f" note c1_LLL multiplies a georgi-vanishing structure here (undetermined)")
    print(f"        Table: (-1/3, 1/3, -1/6);  (solpodd) xi4 = c1_LLR/2 = {cc[2]/2:.10f}")
print("done")
