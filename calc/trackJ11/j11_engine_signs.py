"""Track J11 (3/3): signs of the epsilon terms of the Track J engine (Euclidean m^0 Jacobian Delta, kernels from
calc/trackJ/kernels_d4.json) against the printed Minkowski results, converted with the dictionary of
j11_conventions.py:
    Delta_E = -i Delta_M                 (Gamma_M = i W_E; Delta = gauge variation)
    int_M eps^{mu nu rho sigma} X = -s_M int_E eps_{mu nu rho sigma} X,  s_M = eps^{0123}  (eps_1234 = 1)
    Euclidean P_R  =  Minkowski P_L      (gamma5_E = -gamma5_M), hence: flip the sign of every eps term
                                          and swap R <-> L when going to the papers' right-handed model.
Units: Delta in 1/16 pi^2.  Engine conventions: D = g.(d + iR P_R + iL P_L), psi -> e^{i alpha} psi,
delta X = -d alpha_X + i[alpha_X, X], alpha_A = alpha_R - alpha_L.

(b) BM 2004.14398 (BIMSp1_BonDeGG), (BIMSp1_BonDeGGG): D = d - igG, s psi = i g c psi  =>  A = -gG, alpha = g c.
(c) CFV 2205.10381 (anomalyFerm2), (A21) eps part and (LctA2) eps line: D = d + iA T, delta f = -i alpha T f
    =>  alpha_CFV = -alpha (ours); T_A = (T_R - T_L)/2, V = (R+L)/2, A = (R-L)/2.
"""
import os, sys, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'trackJ'))
from jlib import load_kernels, Delta, FP, comm, ip, gauge_var, dirderiv, refl_fields, Cfg   # noqa: E402

rng = np.random.default_rng(20261119)
ker = load_kernels(4)
ok_all = True
def report(name, err, scale, tol=1e-8):
    global ok_all
    good = abs(err) < tol*max(1.0, abs(scale)); ok_all &= good
    print(f"[{'PASS' if good else 'FAIL'}] {name}: |err|={abs(err):.2e} (scale {abs(scale):.2e})")
EPS = []
for p in itertools.permutations(range(4)):
    s = 1
    for i in range(4):
        for j in range(i+1, 4):
            if p[i] > p[j]: s = -s
    EPS.append((p, s))
def Dl(a, f, **kw): return Delta(ker, 4, a, f, **kw)
def Dodd(a, f): return 0.5*(Dl(a, f) - Dl(a.reflect(0), refl_fields(f)))

s_M = +1      # eps^{0123} of BM / BS (stated)
FLIP = -1     # Euclidean R-model = Minkowski L-model; L-model eps terms = - R-model eps terms

print("== (b) R-only engine model vs BM components, converted")
# BM R-model, Minkowski, matrix form (common factor 1/16pi^2 pulled out, hbar = 1):
#   Delta_M^BM = -(g^3/3) F_d[c;G] - (g^4/18) F_D[c;G],   F_d = eps int tr(c {d_rho G_mu, d_sigma G_nu}),
#   F_D = -6i eps int tr(c d_sigma(G_mu G_nu G_rho))       (group identities checked in j11_wz_relsign.py, part A)
# with G = -A/g, c = alpha/g:  F_d = (1/g^3) Q1[alpha;A],  F_D = (6i/g^4) Q2[alpha;A]  where
#   Q1 = eps int tr(alpha {d_rho A_mu, d_sigma A_nu}),  Q2 = eps int tr(alpha d_sigma(A_mu A_nu A_rho))
#   => Delta_M^BM = -(1/3) Q1 - (6i/18) Q2 = -(1/3) Q1 - (i/3) Q2    (Minkowski eps^{..}, BM index slots)
# ours (Euclidean R = Minkowski L):  Delta_E = -i * FLIP * (-s_M) * [ -(1/3) Q1_E - (i/3) Q2_E ]
cQ1 = -1j*FLIP*(-s_M)*(-1/3); cQ2 = -1j*FLIP*(-s_M)*(-1j/3)
print(f"   predicted Delta_odd^E = ({cQ1:.6f}) Q1_E + ({cQ2:.6f}) Q2_E")
def Q1(alpha, A): return sum(e*ip(alpha, A[m].D(r)*A[n].D(s) + A[n].D(s)*A[m].D(r)) for (m, n, r, s), e in EPS)
def Q2(alpha, A): return sum(e*ip(alpha, (A[m]*A[n]*A[r]).D(s)) for (m, n, r, s), e in EPS)
for trial in range(3):
    c = Cfg(rng, 4, 3); alpha, A = c.par(), c.vec(); f = {'R': A}
    do = Dodd(alpha, f); pred = cQ1*Q1(alpha, A) + cQ2*Q2(alpha, A)
    report(f"b{trial}: Delta_odd(engine) = converted BM (with chirality flip)", do - pred, do)
    predno = -cQ1*Q1(alpha, A) - cQ2*Q2(alpha, A)
    print(f"      without the chirality flip the mismatch would be {abs(do - predno):.3e} (= 2|Delta_odd| = {2*abs(do):.3e})")
# even-sector anchor with the same dictionary (no chirality flip needed): BM (BIMSp1_BonDeG)
#   Delta_M ⊃ (g^2/3) S2 int d^mu c_a d^2 G^a_mu  = (1/3) int tr(d^mu alpha d^2 ... )  -> see trackJ.tex; done by hand in the note.

print("\n== (c1) general (R,L): Delta_odd(engine) vs CFV eq.(anomalyFerm2) eps part, -tr[T_A a2^eps] with (A21)")
def VA(f):
    R, L = f['R'], f.get('L')
    if L is None: L = [FP() for _ in R]
    V = [0.5*(r+l) for r, l in zip(R, L)]; Ax = [0.5*(r-l) for r, l in zip(R, L)]
    return V, Ax
def strengths(V, Ax):
    Vmn = {}; Amn = {}
    for m in range(4):
        for n in range(4):
            if m == n: continue
            Vmn[(m, n)] = V[n].D(m) - V[m].D(n) + 1j*comm(V[m], V[n]) + 1j*comm(Ax[m], Ax[n])
            Amn[(m, n)] = Ax[n].D(m) - Ax[m].D(n) + 1j*comm(V[m], Ax[n]) + 1j*comm(Ax[m], V[n])
    return Vmn, Amn
def a2eps(f):
    """eps_{mu nu alpha beta}[ V_mn V_ab + 1/3 A_mn A_ab - 8i/3 (A_a A_b V_mn + A_a V_mn A_b + V_mn A_a A_b) - 32/3 A_m A_n A_a A_b ]
    (CFV eq. A21, first line, without 1/16pi^2), as an FP"""
    V, Ax = VA(f); Vmn, Amn = strengths(V, Ax)
    tot = FP()
    for (m, n, a, b), e in EPS:
        t = Vmn[(m, n)]*Vmn[(a, b)] + (1/3)*(Amn[(m, n)]*Amn[(a, b)]) \
            - (8j/3)*(Ax[a]*Ax[b]*Vmn[(m, n)] + Ax[a]*Vmn[(m, n)]*Ax[b] + Vmn[(m, n)]*Ax[a]*Ax[b]) \
            - (32/3)*(Ax[m]*Ax[n]*Ax[a]*Ax[b])
        tot = tot + e*t
    return tot
# CFV: delta Gamma_M = -int tr[(alpha_C,R - alpha_C,L)/2 a2eps]_M.  Ours -> M chirality: R<->L, alpha_C = -alpha:
#   (alpha_C,R^M - alpha_C,L^M)/2 = (alpha_R - alpha_L)/2 = alpha_A/2 ;  a2eps even in A (A^M = -A) ; V same.
#   Delta_E = -i * (-1) * (-s) * int_E tr[alpha_A/2 a2eps_E] = -i s int_E tr[alpha_A/2 a2eps_E]
def a2eps_parts(f):
    """the four structures of (A21) eps part separately (FPs), CFV coefficients NOT included"""
    V, Ax = VA(f); Vmn, Amn = strengths(V, Ax)
    S = [FP(), FP(), FP(), FP()]
    for (m, n, a, b), e in EPS:
        S[0] = S[0] + e*(Vmn[(m, n)]*Vmn[(a, b)])
        S[1] = S[1] + e*(Amn[(m, n)]*Amn[(a, b)])
        S[2] = S[2] + e*(Ax[a]*Ax[b]*Vmn[(m, n)] + Ax[a]*Vmn[(m, n)]*Ax[b] + Vmn[(m, n)]*Ax[a]*Ax[b])
        S[3] = S[3] + e*(Ax[m]*Ax[n]*Ax[a]*Ax[b])
    return S
CFV_COEF = np.array([1, 1/3, -8j/3, -32/3])
rows, rhs = [], []
for trial in range(6):
    c = Cfg(rng, 4, 3); aR, aL, R, L = c.par(), c.par(), c.vec(), c.vec(); f = {'R': R, 'L': L}
    aA = aR - aL
    rows.append([ip(0.5*aA, S) for S in a2eps_parts(f)]); rhs.append(Dodd(aA, f))
M = np.array(rows); b = np.array(rhs)
x, *_ = np.linalg.lstsq(M, b, rcond=None)
print("   singular values:", np.round(np.linalg.svd(M, compute_uv=False), 4), "(N = 3: eps tr[a A^4] is identically 0 for 2x2 matrices)")
print("   fit Delta_odd = sum_i x_i int tr[alpha_A/2 S_i]:  x =", np.round(x, 10), " residual", np.abs(M@x - b).max())
report("c1: fit residual (6 configs, 4 structures)", np.abs(M@x - b).max(), np.abs(b).max())
ratio = x/CFV_COEF
print("   x / (CFV coefficients 1, 1/3, -8i/3, -32/3) =", np.round(ratio, 10))
report("c1: all four structures in CFV's ratios", np.ptp(ratio), 1)
cfit = ratio.mean()
print(f"   common factor {cfit:.10f} ; dictionary predicts -i*s with s = eps^0123 of CFV's results")
s_cfv = (cfit/(-1j)).real
print(f"   => CFV's printed eps terms correspond to eps^0123 = {s_cfv:+.0f} (with gamma5 = i g0g1g2g3, P_R right-handed)")
report("c1: CFV eps-part corresponds to eps^0123=+1 i.e. tr[g^m g^n g^r g^s g5] = -4i eps (not the +4i of their l.1031)",
       cfit + 1j, 1)
# R-only special case: a2eps reduces to the consistent anomaly
c = Cfg(rng, 4, 3); alpha, A = c.par(), c.vec(); f = {'R': A}
r_only = Dodd(alpha, f)/ip(0.5*alpha, a2eps(f))
report("c1': R-only: same factor", r_only - cfit, 1)

print("\n== (c2) CFV eq.(LctA2), eps line: Delta_odd + delta C_eps = Delta_odd[R alone] + Delta_odd[L alone] ?")
def Ceps_raw(f):
    """eps^{mu nu a b} Tr{ 8/3 d_m V_n {V_a, A_b} + 4i V_m V_n V_a A_b + 4/3 i V_m A_n A_a A_b }  (no 1/16pi^2)"""
    V, Ax = VA(f); tot = 0.0
    for (m, n, a, b), e in EPS:
        X = (8/3)*(V[n].D(m)*(V[a]*Ax[b] + Ax[b]*V[a])) + 4j*(V[m]*V[n]*V[a]*Ax[b]) + (4j/3)*(V[m]*Ax[n]*Ax[a]*Ax[b])
        tot += e*X.integ_tr()
    return tot
# prediction: C_E = -i * S_ct,M = -i * (-s) * FLIPct * int_E(...ours),  FLIPct = -1 (eps line odd in A)  => C_E = -i s int_E(...)
pred_c = -1j*s_M
rows, rhs = [], []
for trial in range(3):
    c = Cfg(rng, 4, 2); aR, aL, R, L = c.par(), c.par(), c.vec(), c.vec(); f = {'R': R, 'L': L}
    lhs0 = Dodd(aR - aL, f)
    sep = Dodd(aR, {'R': R}) + Dodd((-1)*aL, {'L': L})
    dC = dirderiv(Ceps_raw, f, gauge_var(aR, aL, f), deg=4)
    rows.append(dC); rhs.append(sep - lhs0)
rows = np.array(rows); rhs = np.array(rhs)
cc = rhs/rows
print("   (Delta_R + Delta_L - Delta_odd)/delta C_raw =", np.round(cc, 10))
report("c2: constant ratio (eps line of LctA2 = Bardeen counterterm in the engine's normalisation)", np.ptp(cc), 1)
print(f"   fitted counterterm factor {cc.mean():.10f}; dictionary with s = +1 predicts {pred_c}")
print(f"   FINDING: engine needs C_E = ({cc.mean():.4f}) C_raw/16pi^2; LctA2 as printed + dictionary gives ({pred_c}) C_raw/16pi^2:")
print("            same sign/phase (consistent with s = +1), magnitude ratio", abs(cc.mean()/pred_c), "(see j11_cfv_lct.py)")
report("c2: phase of the LctA2 eps line consistent with s = +1", np.angle(cc.mean()/pred_c), 1, tol=1e-9)

print("\nALL PASS" if ok_all else "\nSOME FAILED")
sys.exit(0 if ok_all else 1)
