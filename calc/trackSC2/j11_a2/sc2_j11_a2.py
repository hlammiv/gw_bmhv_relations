"""SC2 / J11 remainder (B7): the non-abelian Seeley-DeWitt coefficient a_2(x; D_A^2) evaluated directly, for chiral (R, L).

B7 claims  [J_m]_{m^0} = (i/16 pi^2) int tr[alpha_A g5 a_2(x; D_A^2)],  alpha_A = alpha_R - alpha_L,
D_A = gamma_mu (d_mu + i R_mu P_R + i L_mu P_L)  (Euclidean, hermitian gammas, g5 = g1 g2 g3 g4, trackJ.tex Sec. 2).
Until now the m^0 term was obtained from Feynman-diagram kernels (calc/trackJ/j1_kernels.wl -> kernels_d4.json);
a_2 was evaluated explicitly only for the abelian case (calc/predraft/a2_abelian.py).

Method here (no import of the existing code):
  * D_A^2 written as d^2 + a_rho d_rho + b with (4N x 4N) matrix coefficients; Gilkey form nabla = d + w, w = a/2,
    E = b - d.w - w.w, Omega = [nabla, nabla];  a_2 = E^2/2 + (1/6) nabla^2 E + (1/12) Omega_{mu nu} Omega_{mu nu}
    (Vassilevich (4.27) in flat space, D = -(nabla^2 + E)), evaluated as matrix-valued Fourier polynomials with integer
    momenta (exact derivatives), random non-commuting N x N fields R_mu, L_mu.
  * Y(q) := i tr_Dirac[g5 a_2](q) is the colour-matrix density: Delta = sum_q tr_c[alpha_A(-q) Y(q)]  (units 1/16pi^2).
Comparisons, all on the same random fields:
  (1) the B7 kernels (kernels_d4.json, read as data only): Y_ker(q) = sum_{n,chi} sum_{p1+..+pn=q} X^chi1(p1)..X^chin(pn) K^chi(p);
      full functional (parity even and odd), all chirality assignments, n <= 4;
  (2) parity-even part vs CFV 2205.10381 (A21)/(A22) non-eps part a_2^{eps-slash}, typed in from the paper and translated with the
      trackJ11 dictionary (Delta_E = -i Delta_M, alpha_CFV = -alpha, chirality flip A -> -A; two contractions: int_M = -i int_E):
         Delta_E^even = -(1/2) int tr[alpha_A a_2^{eps-slash}(V, A)]_E,  V = (R+L)/2, A = (R-L)/2;
  (3) sterile partner (L = 0), parity-even part vs 2004.14398 (BIMSp1_BonDeG), (..GG), (..GGG), typed in from the paper,
      A = -gG, alpha = g c:  Delta_E^even = int tr alpha { -(1/3) d_mu d^2 A_mu + (i/3)[A_mu, d^2 A_mu - 2 d_mu d.A]
                                                          + (1/3) d_nu (A_m A_m A_nu - A_m A_nu A_m + A_nu A_m A_m) }.
"""
import numpy as np, itertools, json, sys, os
from fractions import Fraction

rng = np.random.default_rng(20261120)
D = 4
# ---------------- Fourier polynomials, integer momenta ----------------
class FP:
    def __init__(self, d=None): self.d = d if d is not None else {}
    def __add__(a, b):
        r = dict(a.d)
        for k, v in b.d.items(): r[k] = r[k] + v if k in r else v
        return FP(r)
    def __neg__(a): return FP({k: -v for k, v in a.d.items()})
    def __sub__(a, b): return a + (-b)
    def __mul__(a, b):
        if isinstance(b, FP):
            r = {}
            for k1, v1 in a.d.items():
                for k2, v2 in b.d.items():
                    k = tuple(x + y for x, y in zip(k1, k2)); m = v1 @ v2
                    r[k] = r[k] + m if k in r else m
            return FP(r)
        return FP({k: v * b for k, v in a.d.items()})
    __rmul__ = lambda a, c: a * c
    def lmul(a, M): return FP({k: M @ v for k, v in a.d.items()})
    def rmul(a, M): return FP({k: v @ M for k, v in a.d.items()})
    def D(a, mu): return FP({k: 1j * k[mu] * v for k, v in a.d.items()})
    def kron(a, M): return FP({k: np.kron(M, v) for k, v in a.d.items()})   # Dirac (x) colour
    def reflect(a, axis=0, sign=1):
        return FP({tuple(-x if i == axis else x for i, x in enumerate(k)): sign * v for k, v in a.d.items()})
def comm(a, b): return a * b - b * a
def zero(): return FP({})

# ---------------- gamma matrices (Euclidean, hermitian), g5 = g1 g2 g3 g4 ----------------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
GAM = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (sx, sy, sz)] + [np.block([[Z2, I2], [I2, Z2]])]
G5 = GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]
assert np.allclose(G5 @ G5, np.eye(4))
eps_chk = np.trace(G5 @ GAM[0] @ GAM[1] @ GAM[2] @ GAM[3]); assert abs(eps_chk - 4) < 1e-12   # tr g5 g1g2g3g4 = 4 eps_1234
PR, PL = (np.eye(4) + G5) / 2, (np.eye(4) - G5) / 2

def a2_density(R, L, N):
    """Y(q) = i tr_D[g5 a_2(D_A^2)](q) as an FP of N x N matrices."""
    I = np.eye(N)
    g = [np.kron(GAM[m], I) for m in range(4)]
    V = [R[m].kron(PR) + L[m].kron(PL) for m in range(4)]           # 4N x 4N
    gV = zero()
    for m in range(4): gV = gV + V[m].lmul(g[m])                    # gamma.V
    a = [(gV.lmul(g[r]) + gV.rmul(g[r])) * 1j for r in range(4)]   # a_r = i(g_r gV + gV g_r)
    b = zero()
    for m in range(4):
        for n in range(4):
            b = b + V[n].D(m).lmul(g[m] @ g[n]) * 1j
    b = b - gV * gV
    w = [x * 0.5 for x in a]
    E = b
    for r in range(4): E = E - w[r].D(r) - w[r] * w[r]
    # nabla^2 E (adjoint)
    NE = [E.D(r) + comm(w[r], E) for r in range(4)]
    L2E = zero()
    for r in range(4): L2E = L2E + NE[r].D(r) + comm(w[r], NE[r])
    Om2 = zero()
    for m in range(4):
        for n in range(4):
            if m == n: continue
            O = w[n].D(m) - w[m].D(n) + comm(w[m], w[n]); Om2 = Om2 + O * O
    A2 = E * E * 0.5 + L2E * (1 / 6) + Om2 * (1 / 12)
    G5N = np.kron(G5, I)
    out = {}
    for k, M in A2.d.items():
        Mg = (G5N @ M).reshape(4, N, 4, N)
        out[k] = 1j * np.einsum('aiaj->ij', Mg)
    return FP(out)

# ---------------- kernels (data) ----------------
KJ = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'trackJ', 'kernels_d4.json')
raw = json.load(open(KJ))
KER = {}
for n, chi, mus, rules in raw:
    ex = np.array([r[0] for r in rules], dtype=int).reshape(len(rules), n, 4)
    cf = np.array([complex(float(Fraction(r[1])), float(Fraction(r[2]))) for r in rules])
    KER.setdefault((n, chi), {})[tuple(mus)] = (ex, cf)
def kval(n, chi, mus, ps):
    t = KER.get((n, chi), {}).get(mus)
    if t is None: return 0
    ex, cf = t
    return np.sum(cf * np.prod(np.prod(np.asarray(ps, float)[None] ** ex, axis=2), axis=1))
def kernel_density(R, L, N, sterile=False):
    fields = {'R': R} if sterile else {'R': R, 'L': L}
    out = {}
    for n in range(1, 5):
        for chi in itertools.product(fields.keys(), repeat=n):
            cs = ''.join(chi)
            if (n, cs) not in KER: continue
            slots = []
            for c in chi:
                modes = sorted(set(k for m in range(4) for k in fields[c][m].d))
                slots.append([(k, [fields[c][m].d.get(k, np.zeros((N, N))) for m in range(4)]) for k in modes])
            for combo in itertools.product(*slots):
                ps = [k for k, _ in combo]
                q = tuple(sum(p[i] for p in ps) for i in range(4))
                acc = np.zeros((N, N), complex)
                for mus in itertools.product(range(4), repeat=n):
                    kv = kval(n, cs, mus, ps)
                    if kv == 0: continue
                    M = np.eye(N, dtype=complex)
                    for (k, mats), mu in zip(combo, mus): M = M @ mats[mu]
                    acc += kv * M
                out[q] = out[q] + acc if q in out else acc
    return FP(out)

# ---------------- random fields ----------------
def rand_field(N, nmodes=2, mom=2):
    comps = [dict() for _ in range(4)]
    for _ in range(nmodes):
        k = tuple(int(x) for x in rng.integers(-mom, mom + 1, size=4))
        for m in range(4):
            comps[m][k] = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
    return [FP(c) for c in comps]
def reflect_fields(F, axis=0):
    return [F[m].reflect(axis, -1 if m == axis else 1) for m in range(4)]
def maxdiff(Y1, Y2):
    keys = set(Y1.d) | set(Y2.d); z = None
    sc = max([np.abs(v).max() for v in Y1.d.values()] + [1e-300])
    return max(np.abs(Y1.d.get(k, 0) - Y2.d.get(k, 0)).max() for k in keys) / sc, sc
def even_part(fun, R, L):
    Y1 = fun(R, L); Y2 = fun(reflect_fields(R), reflect_fields(L))
    Y2r = FP({tuple(-x if i == 0 else x for i, x in enumerate(k)): v for k, v in Y2.d.items()})
    return (Y1 + Y2r) * 0.5, (Y1 - Y2r) * 0.5

# ---------------- CFV (A21)/(A22), non-eps part, Euclidean contractions ----------------
def cfv_a2_noneps(R, L):
    V = [(R[m] + L[m]) * 0.5 for m in range(4)]; A = [(R[m] - L[m]) * 0.5 for m in range(4)]
    def DV(X, m): return X.D(m) + comm(V[m], X) * 1j
    Vmn = [[V[n].D(m) - V[m].D(n) + comm(V[m], V[n]) * 1j + comm(A[m], A[n]) * 1j for n in range(4)] for m in range(4)]
    Amn = [[A[n].D(m) - A[m].D(n) + comm(V[m], A[n]) * 1j + comm(A[m], V[n]) * 1j for n in range(4)] for m in range(4)]
    divA = zero()
    for m in range(4): divA = divA + DV(A[m], m)
    t = zero()
    for n in range(4): t = t + DV(DV(divA, n), n) * (4 / 3)
    for m in range(4):
        DVm = zero()
        for n in range(4): DVm = DVm + DV(Vmn[m][n], n)
        t = t + comm(A[m], DVm) * (8j / 3)
        for n in range(4): t = t + comm(Amn[m][n], Vmn[m][n]) * (-2j / 3)
    for m in range(4):
        t = t + A[m] * divA * A[m] * (-8)
        for n in range(4):
            S = DV(A[n], m) + DV(A[m], n); AA = A[m] * A[n]
            t = t + (S * AA + AA * S) * (-8 / 3)
    A2s = zero()
    for n in range(4): A2s = A2s + A[n] * A[n]
    t = t + (divA * A2s + A2s * divA) * (4 / 3)
    return t * (-0.5)          # Delta_E^even = -(1/2) int tr[alpha_A a2^{eps-slash}]

def bm_even(A):
    """2004.14398 parity-even breaking, sterile partner, translated (see docstring); returns Y with Delta = sum tr alpha Y."""
    t = zero()
    lap = lambda X: X.D(0).D(0) + X.D(1).D(1) + X.D(2).D(2) + X.D(3).D(3)
    divA = A[0].D(0) + A[1].D(1) + A[2].D(2) + A[3].D(3)
    for m in range(4):
        t = t + lap(A[m]).D(m) * (-1 / 3)
        t = t + comm(A[m], lap(A[m]) - divA.D(m) * 2) * (1j / 3)
    for nu in range(4):
        s = zero()
        for m in range(4):
            s = s + A[m] * A[m] * A[nu] - A[m] * A[nu] * A[m] + A[nu] * A[m] * A[m]
        t = t + s.D(nu) * (1 / 3)
    return t

ok = True
def rep(name, val, tol=1e-10):
    global ok
    good = val < tol; ok &= good
    print(f"   [{'PASS' if good else 'FAIL'}] {name}: rel. max deviation {val:.2e}")

print("(0) abelian check (N = 1, sterile): a_2 density vs kernels")
R = rand_field(1); L = [zero() for _ in range(4)]
Ya = a2_density(R, L, 1); Yk = kernel_density(R, L, 1, sterile=True)
rep("abelian, full functional", maxdiff(Ya, Yk)[0])

for N, trials in ((2, 2), (3, 1)):
    for tr in range(trials):
        print(f"\n(1)-(2) general (R, L), N = {N}, trial {tr}")
        R = rand_field(N); L = rand_field(N)
        Ya = a2_density(R, L, N); Yk = kernel_density(R, L, N)
        d, sc = maxdiff(Ya, Yk); rep(f"a_2 density = B7 kernels, full (even + odd), scale {sc:.2e}", d)
        ev, od = even_part(lambda r, l: a2_density(r, l, N), R, L)
        print(f"      parity-even / odd magnitudes: {max(np.abs(v).max() for v in ev.d.values()):.3e} / {max(np.abs(v).max() for v in od.d.values()):.3e}")
        Yc = cfv_a2_noneps(R, L)
        rep("parity-even (non-eps) part of a_2 = CFV (A21)/(A22) non-eps, translated", maxdiff(ev, Yc)[0])
        # the same with the opposite overall sign / without the chirality flip would fail by 2:
        print(f"      (control: with A -> -A undone, deviation {maxdiff(ev, cfv_a2_noneps(L, R))[0]:.2f})")
    print(f"\n(3) sterile partner, N = {N}: parity-even part vs 2004.14398 breaking functionals")
    R = rand_field(N); L = [zero() for _ in range(4)]
    ev, od = even_part(lambda r, l: a2_density(r, l, N), R, L)
    rep("parity-even part of a_2 = BM (BIMSp1_BonDeG + ..GG + ..GGG), translated", maxdiff(ev, bm_even(R))[0])
print("\nALL PASS" if ok else "\nSOME FAILED"); sys.exit(0 if ok else 1)
