"""B1: brute-force checks at integer n = 1, 2, 3 of every fixed-momentum closed form used in trackF_fermion.tex.

Explicit finite matrices on the transverse Fock space with the TOTAL-LEVEL truncation N_B + N_F <= L
(tf2_sparse.LevelTransverse; revision after referee 4, D6).  DD is built from its level-conserving hops, and the script
asserts DD.DD == 2w N_tot as matrices on the truncated space; resolvents and heat kernels then use that verified
diagonal.  Only E = exp(i khat.x) is truncated (dense expm of the truncated x; Poisson tail).  Unconstrained notation of trackF.tex Sec. 5.2: D(q) = i qslash + DD,
G(q) = (-i qslash + DD)(q^2 + DD^2)^-1, 4D gammas commute with transverse operators.

Closed forms tested (Phi(t) = exp(-lam beta) exp(-i beta kappa.a^dag)|0>, u = e^{-2wt}, beta = 1-u, lam = khat^2/2w,
kappa = khat/sqrt(2w); every "int dt" is int_0^inf dt e^{-t q^2} ...):
 C1  Feynman state  S|0> = sum_M V_M(-K) G(q) V_M(K)|0>
       = int dt { i qslash (2+n u) Phi + u [ i(3+(n-1)u) khat.psi^dag + sqrt(2w) psi^dag.a^dag ] Phi }        (all components)
 C2  gauge state    D(p) E^dag G(q) E D(p)|0>
       = int dt { i pslash qslash pslash Phi - i (u p^2 + beta qslash pslash) khat.psi^dag Phi - u sqrt(2w) pslash khat.a^dag Phi }
     (a1_selfenergy_integrand.py tested the <0| component of this with the wrong sign, -i instead of +i; that is its only FAIL.)
 C3  charge-mismatch Ward remainder (charge operator Y = Y_R on even forms, Y_L on odd forms; 4D-polarization vertices
     gamma^mu Y E, transverse vertices Y_LR c_a E, external zero-transfer probe i gamma^mu Y):
       R^mu = <0| Lambda^mu_Y |0> - Y_R <0| Lambda^mu_{Y=1} ... |0>   at the integrand level
            = (Y_L - Y_R) [ Y_R^2 F4 + Y_LR^2 XT ],
       F4 = -2i gamma^mu sum_N P_N 2wN/(q^2+2wN)^2,     XT = i n qslash gamma^mu qslash sum_N P_N /(q^2+2w(N+1))^2;
     and for the K_M K_N (gauge) part with Y_LR = 0 (vertices (-kslash) Y E):
       R_xi^mu = (Y_L - Y_R) Y_R^2  i kslash gamma^mu kslash sum_N P_N 2wN/(q^2+2wN)^2.
 C4  core-coupled (delta^n(xhat)) photon: sum over the level-2j states of |psi(0)|^2 / |psi_0(0)|^2 = (n/2)_j / j!, and only
     0-forms are nonzero at the origin.
 C5  vacuum-polarization traces of trackF.tex Sec. 6 (restored; the earlier N_B <= KB truncation cut DD's level blocks
     and produced spurious edge states):  T0 = Tr[E e^{-t1 H} E'^dag e^{-t2 H}] = coth^n(wT) e^{-Q},  Str = e^{-Q}.
"""
import sys
import numpy as np
from math import factorial
from scipy.integrate import quad_vec
from scipy.linalg import expm
from scipy.special import poch
from tf2_common import GAM, PR, sl
from tf2_sparse import LevelTransverse

ok = True
def report(name, dev, tol):
    global ok
    good = bool(dev < tol); ok &= good
    print(f"   {name}: {dev:.1e}  {'OK' if good else 'FAIL'}", flush=True)

w = 1.3
cases = [(1, 60, np.array([1.1])), (2, 22, np.array([0.9, -0.5])), (3, 13, np.array([0.5, -0.4, 0.6]))]
p = np.array([0.3, -0.2, 0.5, 0.4]); k = np.array([0.25, 0.1, -0.3, 0.2]); q = p - k; q2 = q @ q; p2 = p @ p
YR, YL, YLR = 0.83, 0.37, 0.61

for n, L, khat in cases:
    T = LevelTransverse(n, L, w); lam = khat @ khat / (2 * w); kap = khat / np.sqrt(2 * w); dim = T.dim
    print(f"n = {n}: transverse dim {dim} (N_B + N_F <= {L}), lambda = {lam:.4f}", flush=True)
    H = (T.DD @ T.DD).toarray(); ev = 2 * w * T.Ntot
    report("DD^2 == 2w N_tot on the whole truncated space", np.max(np.abs(H - np.diag(ev))), 1e-12); del H
    op = lambda O, X: (O @ X.T).T
    def Rq(X, z=q2, power=1):
        return X / (z + ev)**power
    Em = T.E(khat); Emd = Em.conj().T
    EX = lambda X: X @ Em.T; EdX = lambda X: X @ Emd.T
    def Gq(X):
        Y = Rq(X)
        return -1j * sl(q) @ Y + op(T.DD, Y)
    vac = T.vac.astype(complex); spin = PR[:, 0].astype(complex); v0 = np.outer(spin, vac)
    zf_idx = np.array([i for i, (b, f) in enumerate(T.states) if sum(f) == 0])
    zf_occ = np.array([T.states[i][0] for i in zf_idx])
    zf_fac = np.prod(np.sqrt(np.array([[float(factorial(int(m))) for m in row] for row in zf_occ])), axis=1)
    def coh(beta):
        # exp(-i beta kappa.a^dag)|0> on the 0-forms, truncated at the level cap
        v = np.zeros(dim, complex)
        v[zf_idx] = np.prod((-1j * beta * kap[None, :])**zf_occ, axis=1) / zf_fac
        return v
    kpsid = sum(khat[a] * T.psid[a] for a in range(n)); psad = sum(T.psid[a] @ T.ad[a] for a in range(n))
    kad = sum(khat[a] * T.ad[a] for a in range(n))
    def tint(fun):
        return quad_vec(fun, 0, 50, epsabs=1e-13, epsrel=1e-11, limit=400)[0]
    low = T.Ntot <= L - 4                     # compare components well inside the truncation
    # C1
    Sbf = sum(GAM[m] @ EdX(Gq(EX(GAM[m] @ v0))) for m in range(4)) + sum(op(T.c[a], EdX(Gq(EX(op(T.c[a], v0))))) for a in range(n))
    def c1(t):
        u = np.exp(-2 * w * t); b = 1 - u; Phi = np.exp(-lam * b) * coh(b)
        tr = 1j * (3 + (n - 1) * u) * (kpsid @ Phi) + np.sqrt(2 * w) * (psad @ Phi)
        return np.exp(-t * q2) * (1j * (2 + n * u) * np.outer(sl(q) @ spin, Phi) + u * np.outer(spin, tr))
    report("C1 Feynman state, all components with N <= L-4", np.max(np.abs((Sbf - tint(c1))[:, low])), 1e-9)
    # C2
    Dp = lambda X: 1j * sl(p) @ X + op(T.DD, X)
    bf2 = Dp(EdX(Gq(EX(Dp(v0)))))
    def c2(t):
        u = np.exp(-2 * w * t); b = 1 - u; Phi = np.exp(-lam * b) * coh(b)
        return np.exp(-t * q2) * (1j * np.outer(sl(p) @ sl(q) @ sl(p) @ spin, Phi)
                                  - 1j * np.outer((u * p2 * np.eye(4) + b * sl(q) @ sl(p)) @ spin, kpsid @ Phi)
                                  - u * np.sqrt(2 * w) * np.outer(sl(p) @ spin, kad @ Phi))
    report("C2 gauge state D(p)E^dag G E D(p)|0>, all components with N <= L-4", np.max(np.abs((bf2 - tint(c2))[:, low])), 1e-9)
    # C3 charge mismatch
    Yop = np.where(T.Fdeg % 2 == 0, YR, YL).astype(complex)
    def vertex(Yins, Yint, Ylr, mu):
        ins = lambda X: 1j * GAM[mu] @ (X * Yins[None, :])
        out = sum(GAM[m] @ (EdX(Gq(ins(Gq(EX(GAM[m] @ (v0 * Yint[None, :])))))) * Yint[None, :]) for m in range(4))
        out = out + Ylr**2 * sum(op(T.c[a], EdX(Gq(ins(Gq(EX(op(T.c[a], v0))))))) for a in range(n))
        return out @ vac
    P = lambda N: np.exp(-lam) * lam**N / factorial(N)
    sF = sum(P(N) * 2 * w * N / (q2 + 2 * w * N)**2 for N in range(60))
    sX = sum(P(N) / (q2 + 2 * w * (N + 1))**2 for N in range(60))
    dev = 0
    for mu in range(4):
        Rbf = vertex(Yop, Yop, YLR, mu) - YR * vertex(np.ones(dim, complex), Yop, YLR, mu)
        F4 = -2j * GAM[mu] * sF; XT = 1j * n * sl(q) @ GAM[mu] @ sl(q) * sX
        dev = max(dev, np.max(np.abs(Rbf - (YL - YR) * (YR**2 * F4 + YLR**2 * XT) @ spin)))
    report("C3 mismatch remainder = (Y_L-Y_R)[Y_R^2 F4 + Y_LR^2 XT]", dev, 1e-10)
    def gvertex(Yins, Yint, mu):
        ins = lambda X: 1j * GAM[mu] @ (X * Yins[None, :])
        right = EX(-sl(k) @ (v0 * Yint[None, :]))
        return (-sl(k) @ (EdX(Gq(ins(Gq(right)))) * Yint[None, :])) @ vac
    dev = 0
    for mu in range(4):
        Rg = gvertex(Yop, Yop, mu) - YR * gvertex(np.ones(dim, complex), Yop, mu)
        dev = max(dev, np.max(np.abs(Rg - (YL - YR) * YR**2 * 1j * sl(k) @ GAM[mu] @ sl(k) @ spin * sF)))
    report("C3xi gauge-part remainder = (Y_L-Y_R) Y_R^2 i kslash gamma^mu kslash sum P_N 2wN/(q^2+2wN)^2", dev, 1e-10)
    Yeq = np.full(dim, YR, complex)
    dev = max(np.max(np.abs(vertex(Yeq, Yeq, YLR, mu) - YR * vertex(np.ones(dim, complex), Yeq, YLR, mu))) for mu in range(4))
    report("C3' remainder = 0 for Y_L = Y_R", dev, 1e-12)
    # C4 core weights: 0-form states, product of 1D Hermite values psi_m(0)
    def h0(m):
        m = int(m)
        return 0.0 if m % 2 else (w / np.pi)**0.25 * (-1)**(m // 2) * np.sqrt(float(factorial(m))) / (2**(m // 2) * factorial(m // 2))
    zf = [i for i, (b, f) in enumerate(T.states) if sum(f) == 0]
    amp0 = np.array([np.prod([h0(m) for m in T.states[i][0]]) for i in zf]); NB0 = T.NB[zf]
    rho0 = amp0[NB0 == 0][0]**2
    dev = max(abs(np.sum(amp0[NB0 == 2 * j]**2) / rho0 - poch(n / 2, j) / factorial(j)) for j in range(0, L // 2 + 1))
    report("C4 sum_{level 2j} |psi(0)|^2/rho0 = (n/2)_j/j!", dev, 1e-10)
    # C5 traces (restored); large proper times so that the truncated edge of E is suppressed by e^{-2w t L}
    kh2 = np.roll(khat, 1) * 0.7 + 0.2
    E2d = T.E(kh2).conj().T
    Fpar = np.where(T.Fdeg % 2 == 0, 1.0, -1.0)
    dev0 = devS = 0
    for t1, t2 in ((1.2, 1.5), (1.6, 1.3)):
        e1 = np.exp(-t1 * ev); e2 = np.exp(-t2 * ev)
        M = (Em * e1[None, :]) @ (E2d * e2[None, :])
        Tt = t1 + t2; u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2); qq = u1 * u2
        Q = ((khat @ khat + kh2 @ kh2) * (1 + qq) - 2 * khat @ kh2 * (u1 + u2)) / (4 * w * (1 - qq))
        dev0 = max(dev0, abs(np.trace(M) / (np.cosh(w * Tt) / np.sinh(w * Tt))**n / np.exp(-Q) - 1))
        devS = max(devS, abs(np.sum(np.diag(M) * Fpar) / np.exp(-Q) - 1))
    report("C5 T0 = coth^n(wT) e^-Q (rel.)", dev0, 1e-8)
    report("C5 Str = e^-Q (rel.)", devS, 1e-8)
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
