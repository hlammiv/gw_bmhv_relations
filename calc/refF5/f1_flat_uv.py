"""refF5/f1: UV (rho -> 0) coefficients of the theory-B zero-mode vertex, derived independently in the FLAT limit.

Referee code, written from scratch (does not import calc/trackF3).

Physics.  As all proper times -> 0 the loop momentum L = (l, lhat) is large and the defect scale omega is soft, so the
coefficient h(rho -> 0; n) of int drho/rho rho^(-n/2) is the flat (4+n)-dimensional integrand with external momenta
set to zero:  DD -> -i lhat.c on the internal line (transverse momentum -lhat, from E(-lhat)|0>),
G -> (i lslash - i lhat.c) int dt e^{-t L^2},  photon int ds e^{-s L^2}[delta - (1-xi) s L L].
Transverse operators: Clifford c_a = psi_a^dag - psi_a (c_a c_b + c_b c_a = -2 delta_ab), explicit Jordan-Wigner
matrices for n = 1..6; external state = Fock vacuum (0-form).  Charges: 4D-polarization vertices gamma^nu Y with
Y = Ybar - delta (-1)^F (Y_R on even, Y_L on odd forms), transverse vertices Y_LR c_a.
Gaussian average with <L_M L_N> = delta_MN/(2 rho) over all 4+n components.
Normalisation (units i e^2 (4pi)^(-2-n/2), Lambda_L = -int ... as in the author's note):
   Feynman:  h_F = -C_F/4,   C_F/(2rho) = <sum_N F_N A F_N...>;  simplex int ds dt1 dt2 delta(rho-sum) = rho^2/2
   gauge  :  h_G = -C_G/24,  C_G/(4rho^2) = <...>;               int s over simplex = rho^3/6
so that Lambda = int drho/rho rho^(-n/2) [h_F - (1-xi) h_G] + finite and pole = -2 h(n=0)/n, local n/n term -2 h'(0).
Prediction to test: Y = 1:  h_F = 1 + n + ..., h_G = 1 + (5/12) n + ...;   mismatch remainder R = -2 h1.
"""
import itertools
import numpy as np

def gammas():
    s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex); Z = np.zeros((2, 2), complex)
    g = [np.block([[Z, -1j * s], [1j * s, Z]]) for s in (sx, sy, sz)] + [np.block([[Z, s0], [s0, Z]])]
    for a in range(4):
        for b in range(4):
            assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * np.eye(4))
    return g
GAM = gammas()

def clifford(n):
    """psi_j by Jordan-Wigner on 2^n; returns c_j, parity P, vacuum index 0 (all empty)."""
    sm = np.array([[0, 1], [0, 0]], float)      # annihilator on (|0>,|1>)
    zz = np.diag([1., -1.]); I2 = np.eye(2)
    psis = []
    for j in range(n):
        ops = [zz] * j + [sm] + [I2] * (n - j - 1)
        M = ops[0]
        for o in ops[1:]:
            M = np.kron(M, o)
        psis.append(M)
    cs = [p.T - p for p in psis]
    P = np.eye(1)
    for _ in range(n):
        P = np.kron(P, zz)
    for a in range(n):
        for b in range(n):
            assert np.allclose(cs[a] @ cs[b] + cs[b] @ cs[a], -2 * (a == b) * np.eye(2**n))
        assert np.allclose(cs[a] @ P + P @ cs[a], 0)
    return cs, P

def coeffs(n, YR, YL, YLR, ext_charge_op=True):
    cs, P = clifford(n); dT = 2**n; I4 = np.eye(4); IT = np.eye(dT)
    Yop = (YR + YL) / 2 * IT - (YL - YR) / 2 * P
    Yext = Yop if ext_charge_op else YR * IT
    D = 4 + n
    # propagator numerator coefficients: N = sum_M L_M A_M
    A = [np.kron(1j * GAM[a], IT) for a in range(4)] + [np.kron(I4, -1j * cs[a]) for a in range(n)]
    # vertices (without the factor i): F_N (Feynman), V_M (L.Gamma)
    F = [np.kron(GAM[a], Yop) for a in range(4)] + [np.kron(I4, YLR * cs[a]) for a in range(n)]
    V = F
    mu = 3
    Mid = np.kron(GAM[mu], Yext)
    def vac(M):   # <0| . |0> on transverse, keep 4x4
        return M.reshape(4, dT, 4, dT)[:, 0, :, 0]
    e0 = np.zeros((dT, 1)); e0[0, 0] = 1
    Pr = np.kron(I4, e0)                    # (4 dT) x 4 : I4 (x) |0>
    Lrow = [Pr.T @ X for X in F]; Rcol = [X @ Pr for X in F]
    # Feynman: sum_N sum_M F_N A_M Mid A_M F_N
    MA = sum(A[M_] @ Mid @ A[M_] for M_ in range(D))
    CF = sum(Lrow[N_] @ MA @ Rcol[N_] for N_ in range(D))
    # gauge: <(L.V)(L.A) Mid (L.A)(L.V)>: pairings (12)(34), (13)(24), (14)(23), / (4 rho^2)
    sLA = sum(Lrow[a] @ A[a] for a in range(D)); sAR = sum(A[b] @ Rcol[b] for b in range(D))
    CG = sLA @ Mid @ sAR
    CG = CG + sum(Lrow[a] @ A[b] @ Mid @ A[a] @ Rcol[b] for a in range(D) for b in range(D))
    CG = CG + sum(Lrow[a] @ MA @ Rcol[a] for a in range(D))
    hF = -CF / 4; hG = -CG / 24
    # project on gamma^mu (only structure at zero external momentum)
    cF = np.trace(GAM[mu] @ hF) / 4; cG = np.trace(GAM[mu] @ hG) / 4
    resF = np.max(np.abs(hF - cF * GAM[mu])); resG = np.max(np.abs(hG - cG * GAM[mu]))
    assert resF < 1e-12 and resG < 1e-12, (resF, resG)
    return cF.real, cG.real

def poly_in_n(fun, nmax=6, deg=4):
    ns = np.arange(1, nmax + 1); vals = np.array([fun(int(k)) for k in ns])
    c = np.polyfit(ns, vals, deg)
    resid = np.max(np.abs(np.polyval(c, ns) - vals))
    return c[::-1], resid        # ascending

ok = True
def check(name, good):
    global ok
    ok &= bool(good); print(f"   {name}: {'OK' if good else 'FAIL'}")

print("(1) uniform charge Y_R = Y_L = Y_LR = 1: h(n) polynomial coefficients [n^0, n^1, n^2, ...]")
cF, rF = poly_in_n(lambda k: coeffs(k, 1, 1, 1)[0]); cG, rG = poly_in_n(lambda k: coeffs(k, 1, 1, 1)[1])
print("   h_F:", np.round(cF, 10), " fit resid", f"{rF:.1e}")
print("   h_G:", np.round(cG, 10), " fit resid", f"{rG:.1e}")
check("h0_F = h0_G = 1 (residue -2 xi/n gamma^mu)", abs(cF[0] - 1) < 1e-9 and abs(cG[0] - 1) < 1e-9)
check("h1_F = 1, h1_G = 5/12", abs(cF[1] - 1) < 1e-9 and abs(cG[1] - 5 / 12) < 1e-9)

print("\n(2) charge mismatch: R = Lambda_Y - Lambda_Y|_{ext -> Y_R}; fit R(n->0) = -2 h1 as cubic in charges")
rng = np.random.default_rng(1)
mons = [(i, j, k) for i in range(4) for j in range(4) for k in range(4) if i + j + k == 3]
rows, yF, yG, h0max = [], [], [], 0.0
for _ in range(24):
    YR, YL, YLR = rng.uniform(-1.5, 1.5, 3)
    def remF(k, w):
        a = coeffs(k, YR, YL, YLR, True); b = coeffs(k, YR, YL, YLR, False)
        return a[w] - b[w]
    cRF, _ = poly_in_n(lambda k: remF(k, 0)); cRG, _ = poly_in_n(lambda k: remF(k, 1))
    h0max = max(h0max, abs(cRF[0]), abs(cRG[0]))
    rows.append([YR**i * YL**j * YLR**k for i, j, k in mons]); yF.append(-2 * cRF[1]); yG.append(-2 * cRG[1])
rows = np.array(rows)
sF = np.linalg.lstsq(rows, yF, rcond=None)[0]; sG = np.linalg.lstsq(rows, yG, rcond=None)[0]
print(f"   max |h0| of remainder over 24 random charge sets: {h0max:.1e}")
check("remainder has no pole at khat_e = 0 (h0 = 0)", h0max < 1e-9)
def show(s):
    return ' '.join(f"{s[i]:+.6f} YR^{a}YL^{b}YLR^{c}" for i, (a, b, c) in enumerate(mons) if abs(s[i]) > 1e-8)
print("   R_F (n->0):", show(sF))
print("   R_G (n->0, per unit -(1-xi)):", show(sG))
# compare with the author's closed form
def authF(YR, YL, YLR): return (YR - YL) * (YR**2 + YLR**2)
def authG(YR, YL, YLR): return (YR - YL) * (YR - YLR)**2 / 6
tst = rng.uniform(-1, 1, (10, 3))
dF = max(abs(np.array([YR**i * YL**j * YLR**k for i, j, k in mons]) @ sF - authF(YR, YL, YLR)) for YR, YL, YLR in tst)
dG = max(abs(np.array([YR**i * YL**j * YLR**k for i, j, k in mons]) @ sG - authG(YR, YL, YLR)) for YR, YL, YLR in tst)
print(f"   max dev from author's (Y_R-Y_L)(Y_R^2+Y_LR^2) [F], (Y_R-Y_L)(Y_R-Y_LR)^2/6 [G]: {dF:.1e}, {dG:.1e}")
check("author's general-Y_LR mismatch formula (incl. -Y_R Y_LR/3 cross term)", dF < 1e-8 and dG < 1e-8)
print("\nALL OK" if ok else "\nSOME FAILED")
raise SystemExit(0 if ok else 1)
