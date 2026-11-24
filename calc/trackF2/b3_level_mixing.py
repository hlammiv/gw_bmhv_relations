"""B3: the full level-space column Sigma_{J0}(p) (zero mode -> tower) at one loop, theory B, general xi;
bulk locality of its pole and the profile (omega) renormalization.

k-hat averaged states (derived in the note from C1, C2 of b1; rho = beta^2/(8w(s+tau)), x = s/(s+t)):
 Feynman:  Sigma^F|0> = -e^2 (4pi)^(-2-n/2) int ds dt (s+t)^-2 E (s+tau)^(-n/2) {
              i x pslash (2+nu) e^{-rho a.a}|0>  +  u sqrt(2w) [1 + (3+(n-1)u) tau/(2(s+tau))] psi.a e^{-rho a.a}|0> }
 gauge:    Sigma^xi|0> = -(1-xi) e^2 (4pi)^(-2-n/2) int ds dt s (s+t)^-2 E (s+tau)^(-n/2) {
              i x p^2 pslash e^{-rho a.a}|0> - p^2 (u + beta x) beta/(2 sqrt(2w)(s+tau)) psi.a e^{-rho a.a}|0>
              + i u beta pslash/(2(s+tau)) a.a e^{-rho a.a}|0> }
 (a.a = a^dag.a^dag, psi.a = psi^dag.a^dag; e^{-rho a.a}|0> = sum_j (-rho)^j/j! B_j,  psi.a e^{-rho a.a}|0> = sum_j (-rho)^(j-1)/(j-1)! F_j.)

Tests
 (a) the k-hat average itself: at n = 1, 2 the projections of the fixed-k-hat closed forms (C1, C2 of b1) onto
     B_1, B_2, F_1, F_2, integrated over k-hat in R^n with weight e^{-s khat^2}, against the formulas above.
 (b) bulk-locality prediction: pole part of Sigma_{J0} = -e^2(4pi)^-2 (-2/n) <J| xi (i pslash + c.dhat) + (3+xi) M |0>,
     M = dW.(psi^dag+psi) (d-dimensional QED residue with the defect mass as the fermion mass).  Since
     DD|0> = 0, <F_1|c.dhat|0> = -<F_1|M|0> = -sqrt(w/2) n, so
        K_F(n) = <F_1|Sigma^F|0> / [-e^2 (4pi)^(-2-n/2) sqrt(2w)]  ->  -3,
        K_F^xi = <F_1|Sigma^xi|0> / [-(1-xi) e^2 (4pi)^(-2-n/2) sqrt(2w)]  ->  0,
     and <B_j|Sigma|0> (j>=1), <F_j|Sigma|0> (j>=2) have no n x (1/n) term: they are O(n).
"""
import sys
import numpy as np
from math import factorial
from scipy.integrate import quad, nquad
from scipy.special import gamma as Gm, beta as Bt, poch
from tf2_pt import tau, int_xT

ok = True
def report(name, val, ref, tol):
    global ok
    good = abs(val - ref) < tol; ok &= good
    print(f"   {name}: {val:+.10f}  vs  {ref:+.10f}   diff {val-ref:+.1e}  {'OK' if good else 'FAIL'}", flush=True)

p2 = 1.0
normB = lambda j, n: 4**j * factorial(j) * poch(n / 2, j)          # |B_j|^2
normF = lambda j, n: normB(j, n) / (2 * j)                         # |F_j|^2

# ---------------- (a) k-hat average, n = 1, 2 ---------------------------------------------------------------
print("(a) Gaussian k-hat average of the fixed-k-hat projections (n = 1, 2), coefficient of each structure")
w = 1.3; s, t = 0.37, 0.52
u = np.exp(-2 * w * t); b = 1 - u; tu = b / (2 * w)
# Fixed-k-hat projections of C1 (coefficients of i qslash and of the identity) and of C2, derived from the coherent
# state Phi = e^{-lam b} exp(-i b kappa.a^dag)|0> component by component (kappa = khat/sqrt(2w)):
#  <B_1|Phi> = e^{-lam b} (-i b)^2 kappa.kappa,  <B_2|Phi> = e^{-lam b} (-ib)^4 (kappa.kappa)^2 * 8 /(4^2 2!)*... (computed generally below)
from tf2_sparse import SparseTransverse
for n, KB in ((1, 40), (2, 16)):
    T = SparseTransverse(n, KB, w)
    vac = T.vac
    Bv = [vac.copy()]
    R2 = sum(T.a[a].T @ T.a[a].T for a in range(n))
    for j in range(1, 3): Bv.append(R2 @ Bv[-1])
    psad = sum(T.psi[a].T @ T.a[a].T for a in range(n))
    Fv = [None] + [psad @ Bv[j - 1] for j in (1, 2)]
    occ = T.occ
    def coh(beta, kap):
        amp = np.prod([(-1j * beta * kap[d])**occ[:, d] / np.sqrt(np.array([float(factorial(m)) for m in occ[:, d]])) for d in range(n)], axis=0)
        v = np.zeros(T.dim, complex); v[np.arange(T.dB) * T.dF + T.ivac_F] = amp
        return v
    def proj(khat):
        """projections of the transverse factors of C1 and C2 on B_1, B_2, F_1, F_2 at fixed khat (photon weight included)"""
        kap = khat / np.sqrt(2 * w); lam = khat @ khat / (2 * w)
        Phi = np.exp(-lam * b) * coh(b, kap)
        kpsi = sum(khat[a] * (T.psi[a].T @ Phi) for a in range(n)); kad = sum(khat[a] * (T.a[a].T @ Phi) for a in range(n))
        st = {}
        st['Phi'] = Phi; st['F1state'] = 1j * (3 + (n - 1) * u) * kpsi + np.sqrt(2 * w) * (psad @ Phi)
        st['kpsi'] = kpsi; st['kad'] = kad
        wgt = np.exp(-s * khat @ khat)
        return {key: np.array([np.vdot(Bv[1], v), np.vdot(Bv[2], v), np.vdot(Fv[1], v), np.vdot(Fv[2], v)]) * wgt for key, v in st.items()}
    # numerical khat integral (normalised as int d^n khat/(2pi)^n)
    L = 9.0
    if n == 1:
        xs, ws = np.polynomial.legendre.leggauss(160); xs = xs * L; ws = ws * L
        pts = [(np.array([x]), wq) for x, wq in zip(xs, ws)]
    else:
        xs, ws = np.polynomial.legendre.leggauss(90); xs = xs * L; ws = ws * L
        pts = [(np.array([x1, x2]), w1 * w2) for x1, w1 in zip(xs, ws) for x2, w2 in zip(xs, ws)]
    acc = None
    for kh, wq in pts:
        pr = proj(kh)
        acc = {k_: v * wq for k_, v in pr.items()} if acc is None else {k_: acc[k_] + v * wq for k_, v in pr.items()}
    acc = {k_: v / (2 * np.pi)**n for k_, v in acc.items()}
    # predictions (Gaussian algebra):  weight (4pi(s+tau))^(-n/2),  rho = b^2/(8w(s+tu))
    G0 = (4 * np.pi * (s + tu))**(-n / 2); rho = b * b / (8 * w * (s + tu))
    predPhi = G0 * np.array([-rho * normB(1, n), rho**2 / 2 * normB(2, n), 0, 0])
    c = (3 + (n - 1) * u) * tu / (2 * (s + tu))
    predF1 = G0 * np.sqrt(2 * w) * (1 + c) * np.array([0, 0, normF(1, n), -rho * normF(2, n)])
    ck = -1j * b / (2 * np.sqrt(2 * w) * (s + tu))
    predkpsi = G0 * ck * np.array([0, 0, normF(1, n), -rho * normF(2, n)])
    predkad = G0 * ck * np.array([normB(1, n), -rho * normB(2, n), 0, 0])
    for key, pred in (('Phi', predPhi), ('F1state', predF1), ('kpsi', predkpsi), ('kad', predkad)):
        dev = np.max(np.abs(acc[key] - pred))
        good = dev < 1e-9; ok &= good
        print(f"   n={n} {key:8s}: max dev {dev:.1e}  {'OK' if good else 'FAIL'}")

# ---------------- (b) integrated mixing at small n --------------------------------------------------------------
print("\n(b) integrated level mixing; bulk-locality predictions K_F -> -3, K_F^xi -> 0, others O(n)")
def KF_int(n, w, sub):
    def f(x, T):
        s_, t_ = x * T, (1 - x) * T; u_ = np.exp(-2 * w * t_); ta = tau(t_, w); E = np.exp(-x * (1 - x) * T * p2)
        v = (s_ + ta)**(-n / 2) * u_ * (1 + (3 + (n - 1) * u_) * ta / (2 * (s_ + ta)))
        if sub: v -= T**(-n / 2) * (1 + (2 + n) * t_ / (2 * T))
        return T * T**-2 * E * v
    return n * int_xT(f, vmin=-45.0 if sub else -min(300.0, 60.0 / abs(n)))
def KF_ref(n):
    return n * Gm(-n / 2) * p2**(n / 2) * (Bt(1 + n / 2, 1 + n / 2) + (2 + n) / 2 * Bt(1 + n / 2, 2 + n / 2))
def KFxi(n, w):
    def f(x, T):
        s_, t_ = x * T, (1 - x) * T; u_ = np.exp(-2 * w * t_); ta = tau(t_, w); E = np.exp(-x * (1 - x) * T * p2)
        be = -np.expm1(-2 * w * t_)
        return T * s_ * T**-2 * E * (s_ + ta)**(-n / 2) * (-p2 * (u_ + be * x) * be / (2 * np.sqrt(2 * w) * (s_ + ta))) / np.sqrt(2 * w)
    return n * int_xT(f)      # normalised to sqrt(2w); the factor n = |F_1|^2
def B1_int(n, w):
    """<B_1|Sigma|0> / [-e^2 (4pi)^(-2-n/2) i pslash]: Feynman + gauge part at xi = 0 (i.e. (1-xi) = 1)"""
    def f(x, T):
        s_, t_ = x * T, (1 - x) * T; u_ = np.exp(-2 * w * t_); ta = tau(t_, w); E = np.exp(-x * (1 - x) * T * p2)
        be = -np.expm1(-2 * w * t_); rho = be * be / (8 * w * (s_ + ta))
        feyn = x * (2 + n * u_) * (-rho)
        gauge = s_ * (x * p2 * (-rho) + u_ * be / (2 * (s_ + ta)))
        return T * T**-2 * E * (s_ + ta)**(-n / 2) * (feyn + gauge)
    return normB(1, n) * int_xT(f)
def F2_int(n, w):
    def f(x, T):
        s_, t_ = x * T, (1 - x) * T; u_ = np.exp(-2 * w * t_); ta = tau(t_, w); E = np.exp(-x * (1 - x) * T * p2)
        be = -np.expm1(-2 * w * t_); rho = be * be / (8 * w * (s_ + ta))
        return T * T**-2 * E * (s_ + ta)**(-n / 2) * u_ * (1 + (3 + (n - 1) * u_) * ta / (2 * (s_ + ta))) * (-rho)
    return normF(2, n) * int_xT(f)

for w in (0.3, 1.0, 5.0):
    print(f"  w/p^2 = {w}")
    for n in (-0.4, -0.3, -0.2):
        full = KF_int(n, w, False)
        diff = KF_int(n, w, True)
        report(f"n={n:+.2f}: K_F (full) = K_F^ref + difference", full, KF_ref(n) + diff, 1e-7)
    vals = {n: KF_ref(n) + KF_int(n, w, True) for n in (-0.1, -0.05, 0.05, 0.1)}
    print("     K_F at n = -0.1, -0.05, +0.05, +0.1: " + "  ".join(f"{v:+.6f}" for v in vals.values()))
    ext = (vals[-0.05] + vals[0.05]) / 2 - ((vals[-0.1] + vals[0.1]) / 2 - (vals[-0.05] + vals[0.05]) / 2) / 3
    report("     K_F(0) (symmetric extrapolation)", ext, -3.0, 2e-3)
    kx = [KFxi(n, w) for n in (-0.2, -0.1, -0.05)]
    print("     K_F^xi at n = -0.2, -0.1, -0.05: " + "  ".join(f"{v:+.6f}" for v in kx) + "   (-> 0 linearly)")
    good = abs(kx[2]) < abs(kx[1]) < abs(kx[0]) and abs(kx[2] / kx[1] - 0.5) < 0.1; ok &= good
    b1 = [B1_int(n, w) for n in (-0.2, -0.1, -0.05)]; f2 = [F2_int(n, w) for n in (-0.2, -0.1, -0.05)]
    print("     <B_1|Sigma|0>: " + "  ".join(f"{v:+.6f}" for v in b1) + "    <F_2|Sigma^F|0>: " + "  ".join(f"{v:+.6f}" for v in f2))
    good2 = abs(b1[2] / b1[1] - 0.5) < 0.1 and abs(f2[2] / f2[1] - 0.5) < 0.1; ok &= good2
    print(f"     linear in n (no n x 1/n term): {'OK' if good and good2 else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
