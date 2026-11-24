"""Referee J11, part 2: CFV 2205.10381 eq.(LctA2) against CFV's own eq.(A21), inside CFV conventions.

Independent of calc/trackJ11 and calc/trackJ.  Torus engine: fields are trigonometric polynomials on
T^4 (modes |k_i| <= 1), sampled on an N^4 grid with N = 11; derivatives spectral (FFT), integrals = grid
sums.  Both are exact (no aliasing) for the polynomial degrees used here (<= 5 fields).

CFV conventions used literally:
  D f_X = (d + i A^a T^a_X) f_X;  delta A^a = d alpha^a + f_abc alpha^b A^c  (eq. gauge_transformations)
  V = T_V^a A^a, A = T_A^a A^a, T_V = (T_R+T_L)/2, T_A = (T_R-T_L)/2       (eq. VA)
  V_mn, A_mn as in eq.(AVfs)
  L_a Gamma = -tr[T_A^a (a2^eps + a2^noeps)] (anomalyFerm2), Delta_a = -L_a S_ct (defCT)
  => required:  delta_alpha S_ct = + int tr[alpha_a T_A^a a2]   (eps and non-eps parts separately)
All 1/16pi^2 factors stripped on both sides.  eps-sector is metric free; the non-eps sector is tested with
a Euclidean metric (valid: it is a polynomial identity in g, Lorentz covariant).
Representations obey (georgi) exactly: (i) su(3), T_L = U T_R U^dagger; (ii) su(2) spin 1 (R) vs
spin 1/2 + singlet (L) (su(2) has d^{abc}=0); (iii) su(3)+u(1) on C^4, T_L = U T_R U^dagger.
"""
import itertools
import numpy as np

N = 11
rng = np.random.default_rng(20261119)
kgrid = np.fft.fftfreq(N, d=1.0 / N)  # integer wavenumbers
X = np.meshgrid(*([2 * np.pi * np.arange(N) / N] * 4), indexing="ij")
K = np.meshgrid(*([kgrid] * 4), indexing="ij")
P = N ** 4


def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


EPS = [(p, perm_sign(p)) for p in itertools.permutations(range(4))]


def rand_scalar(nmodes=3):
    f = np.zeros((N,) * 4)
    for _ in range(nmodes):
        k = rng.integers(-1, 2, size=4)
        c = rng.normal() + 1j * rng.normal()
        ph = k[0] * X[0] + k[1] * X[1] + k[2] * X[2] + k[3] * X[3]
        f = f + 2 * np.real(c * np.exp(1j * ph))
    f = f + rng.normal()
    return f.reshape(P)


def d_field(F, mu):
    """spectral derivative of array F with leading grid axis (P, ...)"""
    sh = F.shape
    G = F.reshape((N,) * 4 + sh[1:])
    Gk = np.fft.fftn(G, axes=(0, 1, 2, 3))
    kk = K[mu].reshape((N,) * 4 + (1,) * (len(sh) - 1))
    return np.fft.ifftn(1j * kk * Gk, axes=(0, 1, 2, 3)).reshape(sh)


def integ(F):
    return F.sum() * (2 * np.pi) ** 4 / P


def mm(*Ms):
    out = Ms[0]
    for M in Ms[1:]:
        out = np.einsum("pij,pjk->pik", out, M)
    return out


def com(a, b):
    return mm(a, b) - mm(b, a)


def acom(a, b):
    return mm(a, b) + mm(b, a)


def tr(M):
    return np.einsum("pii->p", M)


# ---------------- algebras ----------------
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


def fstruct(T):
    """f_abc from [T^a,T^b] = i f_abc T^c, solved by least squares (works for any faithful rep)"""
    n = len(T)
    B = T.reshape(n, -1).T
    f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            C = (T[a] @ T[b] - T[b] @ T[a]).reshape(-1) / 1j
            sol, *_ = np.linalg.lstsq(B, C, rcond=None)
            assert np.allclose(B @ sol, C)
            f[a, b] = sol.real
    return f


def randU(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Z)
    return Q


def spin(j):
    m = np.arange(j, -j - 1, -1)
    d = len(m)
    Jp = np.zeros((d, d), complex)
    for i in range(1, d):
        Jp[i - 1, i] = np.sqrt(j * (j + 1) - m[i] * (m[i] + 1))
    Jx = (Jp + Jp.T) / 2; Jy = (Jp - Jp.T) / 2j; Jz = np.diag(m).astype(complex)
    return np.array([Jx, Jy, Jz])


def models():
    T = su3(); U = randU(3)
    yield "su(3), T_L = U T_R U^+", T, np.array([U @ t @ U.conj().T for t in T])
    s1 = spin(1); sh = spin(0.5)
    TL = np.zeros((3, 3, 3), complex); TL[:, :2, :2] = sh
    yield "su(2), R = spin 1, L = spin 1/2 + 0", s1, TL
    T4 = np.zeros((9, 4, 4), complex); T4[:8, :3, :3] = su3(); T4[8] = np.diag([1, 1, 1, -3]) / np.sqrt(24)
    U = randU(4)
    yield "su(3)+u(1) on C^4, T_L = U T_R U^+", T4, np.array([U @ t @ U.conj().T for t in T4])


def check_georgi(TR, TL):
    n = len(TR)
    m = 0
    for a, b, c in itertools.product(range(n), repeat=3):
        D = np.trace(TL[a] @ (TL[b] @ TL[c] + TL[c] @ TL[b])) - np.trace(TR[a] @ (TR[b] @ TR[c] + TR[c] @ TR[b]))
        m = max(m, abs(D))
    return m


# ---------------- field building ----------------
def build(Acomp, TV, TA):
    """Acomp: (4, n, P) real components A^a_mu -> V_mu, A_mu (P, d, d) and derivatives"""
    V = [np.einsum("ap,aij->pij", Acomp[m], TV) for m in range(4)]
    Aa = [np.einsum("ap,aij->pij", Acomp[m], TA) for m in range(4)]
    return V, Aa


def strengths(V, A):
    dV = [[d_field(V[n], m) for n in range(4)] for m in range(4)]  # dV[m][n] = d_m V_n
    dA = [[d_field(A[n], m) for n in range(4)] for m in range(4)]
    Vmn = [[dV[m][n] - dV[n][m] + 1j * com(V[m], V[n]) + 1j * com(A[m], A[n]) for n in range(4)] for m in range(4)]
    Amn = [[dA[m][n] - dA[n][m] + 1j * com(V[m], A[n]) + 1j * com(A[m], V[n]) for n in range(4)] for m in range(4)]
    return dV, dA, Vmn, Amn


def a2eps(V, A, Vmn, Amn):
    out = 0
    for (m, n, a, b), s in EPS:
        t = mm(Vmn[m][n], Vmn[a][b]) + mm(Amn[m][n], Amn[a][b]) / 3 \
            - 8j / 3 * (mm(A[a], A[b], Vmn[m][n]) + mm(A[a], Vmn[m][n], A[b]) + mm(Vmn[m][n], A[a], A[b])) \
            - 32 / 3 * mm(A[m], A[n], A[a], A[b])
        out = out + s * t
    return out


def DV(V, Y, m):
    return d_field(Y, m) + 1j * com(V[m], Y)


def a2noeps(V, A, Vmn, Amn):
    # Euclidean contractions
    DA = [[DV(V, A[n], m) for n in range(4)] for m in range(4)]          # DA[m][n] = D_m A_n
    divA = sum(DA[m][m] for m in range(4))
    t1 = 0
    for nu in range(4):
        t1 = t1 + DV(V, DV(V, divA, nu), nu)
    t2 = 0
    for m in range(4):
        DVmn = sum(DV(V, Vmn[m][n], n) for n in range(4))
        t2 = t2 + com(A[m], DVmn)
    t3 = sum(com(Amn[m][n], Vmn[m][n]) for m in range(4) for n in range(4))
    t4 = sum(mm(A[m], divA, A[m]) for m in range(4))
    t5 = sum(acom(DA[m][n] + DA[n][m], mm(A[m], A[n])) for m in range(4) for n in range(4))
    AA = sum(mm(A[n], A[n]) for n in range(4))
    t6 = acom(divA, AA)
    return 4 / 3 * t1 + 8j / 3 * t2 - 2j / 3 * t3 - 8 * t4 - 8 / 3 * t5 + 4 / 3 * t6


def line1_terms(V, A, dV):
    a = b = c = 0
    for (m, n, al, be), s in EPS:
        a = a + s * tr(mm(dV[m][n], acom(V[al], A[be])))
        b = b + s * tr(mm(V[m], V[n], V[al], A[be]))
        c = c + s * tr(mm(V[m], A[n], A[al], A[be]))
    return [integ(a), integ(b), integ(c)]


def line2_terms(V, A, Amn):
    DA = [[DV(V, A[n], m) for n in range(4)] for m in range(4)]
    divA = sum(DA[m][m] for m in range(4))
    M1 = sum(tr(mm(DA[m][n], DA[m][n])) for m in range(4) for n in range(4))
    M2 = tr(mm(divA, divA))
    M3 = sum(tr(mm(com(A[m], A[n]), com(A[m], A[n]))) for m in range(4) for n in range(4))
    M4 = sum(tr(mm(A[m], A[n], A[m], A[n])) for m in range(4) for n in range(4))
    M5 = sum(tr(mm(Amn[m][n], Amn[m][n])) for m in range(4) for n in range(4))
    return [integ(M) for M in (M1, M2, M3, M4, M5)]


def variation(func, Acomp, dAcomp, TV, TA, h=0.5):
    """exact first variation of a polynomial (degree <= 4) functional via the 5-point stencil"""
    vals = {}
    for t in (-2, -1, 1, 2):
        V, A = build(Acomp + t * h * dAcomp, TV, TA)
        vals[t] = np.array(func(V, A))
    return (vals[-2] - 8 * vals[-1] + 8 * vals[1] - vals[2]) / (12 * h)


def gauge_var(Acomp, alpha, f):
    # delta A^a_mu = d_mu alpha^a + f_abc alpha^b A^c_mu
    dal = [d_field(alpha.T, m).T.real for m in range(4)]
    return np.array([dal[m] + np.einsum("abc,bp,cp->ap", f, alpha, Acomp[m]) for m in range(4)])


ok = True
CFV1 = np.array([8 / 3, 4j, 4j / 3])
CFV2 = np.array([-4 / 3, 2, -4 / 3, 4 / 3, 1])
for name, TR, TL in models():
    n = len(TR)
    f = fstruct(TR)
    assert np.allclose(fstruct(TL), f)
    print(f"== {name}: georgi max|D| = {check_georgi(TR, TL):.1e}")
    TV = (TR + TL) / 2; TA = (TR - TL) / 2
    rows1, rhs1, rows2, rhs2 = [], [], [], []
    for cfg in range(3):
        Acomp = np.array([[rand_scalar() for a in range(n)] for m in range(4)]) * 0.6
        alpha = np.array([rand_scalar(2) for a in range(n)])
        dA = gauge_var(Acomp, alpha, f)
        V, A = build(Acomp, TV, TA)
        dV, dAA, Vmn, Amn = strengths(V, A)
        alA = np.einsum("ap,aij->pij", alpha, TA)
        P1 = integ(tr(mm(alA, a2eps(V, A, Vmn, Amn))))
        P2 = integ(tr(mm(alA, a2noeps(V, A, Vmn, Amn))))
        g1 = variation(lambda V_, A_: line1_terms(V_, A_, [[d_field(V_[nn], m) for nn in range(4)] for m in range(4)]),
                       Acomp, dA, TV, TA)
        g2 = variation(lambda V_, A_: line2_terms(V_, A_, strengths(V_, A_)[3]), Acomp, dA, TV, TA)
        rows1.append(g1); rhs1.append(P1); rows2.append(g2); rhs2.append(P2)
        print(f"   cfg {cfg}: |P_eps| = {abs(P1):.3e}, delta(LctA2 line1 as printed) / P_eps = {np.dot(CFV1, g1) / P1:.12f}")
        print(f"            |P_noeps| = {abs(P2):.3e}, delta(LctA2 line2 as printed) / P_noeps = {np.dot(CFV2, g2) / P2:.12f}")
    R1 = np.array(rows1); R2 = np.array(rows2)
    x1, res1, rk1, sv1 = np.linalg.lstsq(R1, np.array(rhs1), rcond=None)
    print("   free fit of the three eps operators:", np.round(x1, 10), " singular values", np.round(sv1, 3))
    print("   ratio fitted / CFV printed:", np.round(x1 / CFV1, 10))
    full = sv1.min() > 1e-6 * sv1.max()
    ok &= np.allclose(x1 / CFV1, 0.5, atol=1e-8) if full else np.isclose(x1[0] / CFV1[0], 0.5)
    if not full: print('   (su(2): eps VVVA, eps VAAA have zero variation -> only the first coefficient is determined)')
    if len(rows2) >= 5 or True:
        x2, res2, rk2, sv2 = np.linalg.lstsq(R2, np.array(rhs2), rcond=None)
        print("   (line 2: only 3 configs vs 5 unknowns; ratio test above is the check)")

print("\nRESULT: eps line of (LctA2) is 2x what cancels CFV's (A21) eps part" if ok else "\nRESULT: factor-2 claim NOT reproduced")
