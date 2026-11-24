"""A1: zero-mode self-energy integrand with a (4+n)-dimensional photon; brute force at n = 1, 2, 3.

Tests (all with explicit finite matrices on the transverse Fock space; LHS never uses the closed forms):
 1. DD^2 = 2w(N_B+N_F) on states below the cutoff; norms |B_j|^2 = 4^j j! (n/2)_j, |F_j|^2 = |B_j|^2/(2j);
    DD B_j = sqrt(2w) 2j F_j, DD F_j = sqrt(2w) B_j.
 2. Heat-kernel identities on the zero mode (u = exp(-2wt), beta = 1-u, Phi = E^dag e^{-tH} E|0>):
      T1  Phi = exp(-lam beta) exp(-i beta kappa.a^dag)|0>
      T2  E^dag DD e^{-tH} E|0>              = i u (khat.psi^dag) Phi
      T3  sum_a c_a E^dag e^{-tH} E c_a|0>    = -n u Phi
      T4  sum_a c_a E^dag DD e^{-tH} E c_a|0> = u [ i(u(n-1) - 1) khat.psi^dag + sqrt(2w) psi^dag.a^dag ] Phi
 3. Full resolvent (spinor x transverse, no heat kernel): the vector  S|0> = sum_M V_M(-K) G(q) V_M(K) |0>  projected on
    |0>, B_1, F_1, F_2 against  int_0^inf dt e^{-t q^2} [closed-form coefficient](t)  (1D quadrature):
      <0|   : i qslash (2 + n u) e^{-lam beta}
      <B_1| : i qslash (2 + n u) (-beta^2 lam) e^{-lam beta}
      <F_1| : u e^{-lam beta} sqrt(2w) [ n + (3 + (n-1)u) beta lam ]
    and the gauge (K_M K_N) part through  (K.V)(-K) G(q) (K.V)(K) = 2D(p) - E^dag D(q) E - D(p) E^dag G(q) E D(p)
    with K.V = (-kslash + khat.c) E for internal momentum q = p - k.
 4. Level-resolved overlaps used in the explicit mode sums of a3/a4:
      sum_{level N} <0|E^dag|N><N|E|0> = P_N(lam),   sum_{level N} <B_1|E^dag|N><N|E|0> = -lam [P_N - 2 P_{N-1} + P_{N-2}].
"""
import sys
import numpy as np
from math import factorial
from scipy.integrate import quad
from scipy.special import poch
from tf2_common import Transverse, GAM, PR, sl

ok = True
def report(name, dev, tol):
    global ok
    good = dev < tol; ok &= good
    print(f"   {name}: {dev:.1e}  {'OK' if good else 'FAIL'}")

w = 1.3
cases = [(1, 60, np.array([1.1])), (2, 22, np.array([0.9, -0.5])), (3, 13, np.array([0.5, -0.4, 0.6]))]
for n, KB, khat in cases:
    T = Transverse(n, KB, w); lam = khat @ khat / (2 * w); kap = khat / np.sqrt(2 * w)
    print(f"n = {n}: transverse dim {T.dim}, lambda = {lam:.4f}")
    # 1. algebra
    low = T.Ntot <= KB - 2
    H = T.DD @ T.DD
    report("DD^2 = 2w N on low states", np.max(np.abs((H - np.diag(2 * w * T.Ntot))[:, low])), 1e-11)
    d = 0
    for j in (1, 2, 3):
        B, F = T.Bj(j), T.Fj(j)
        d = max(d, abs(B @ B / (4**j * factorial(j) * poch(n / 2, j)) - 1), abs(F @ F * 2 * j / (B @ B) - 1),
                np.max(np.abs(T.DD @ B - np.sqrt(2 * w) * 2 * j * F)), np.max(np.abs(T.DD @ F - np.sqrt(2 * w) * B)))
    report("norms and DD action on B_j, F_j (j=1,2,3)", d, 1e-10)
    # 2. heat-kernel identities
    E = T.E(khat); Ed = E.conj().T; vac = T.vac.astype(complex)
    kpsid = sum(khat[a] * T.psT[a].T for a in range(n)); psad = sum(T.psT[a].T @ T.aT[a].T for a in range(n))
    kad = sum(kap[a] * T.aT[a].T for a in range(n))
    from scipy.linalg import expm
    dmax = [0, 0, 0, 0]
    for t in (0.15, 0.6):
        u = np.exp(-2 * w * t); beta = 1 - u; ht = T.heat(t)
        Phi = np.exp(-lam * beta) * (expm(-1j * beta * kad) @ vac)
        dmax[0] = max(dmax[0], np.max(np.abs(Ed @ (ht * (E @ vac)) - Phi)))
        dmax[1] = max(dmax[1], np.max(np.abs(Ed @ (T.DD @ (ht * (E @ vac))) - 1j * u * kpsid @ Phi)))
        dmax[2] = max(dmax[2], np.max(np.abs(sum(T.cT[a] @ (Ed @ (ht * (E @ (T.cT[a] @ vac)))) for a in range(n)) + n * u * Phi)))
        lhs = sum(T.cT[a] @ (Ed @ (T.DD @ (ht * (E @ (T.cT[a] @ vac))))) for a in range(n))
        rhs = u * (1j * (u * (n - 1) - 1) * kpsid @ Phi + np.sqrt(2 * w) * psad @ Phi)
        dmax[3] = max(dmax[3], np.max(np.abs(lhs - rhs)))
    for i in range(4): report(f"T{i+1}", dmax[i], 1e-9)
    # 3. full resolvent
    p = np.array([0.3, -0.2, 0.5, 0.4]); k = np.array([0.25, 0.1, -0.3, 0.2]); q = p - k; q2 = q @ q
    Hinv = np.linalg.inv(q2 * np.eye(T.dim) + H)      # (q^2 + DD^2)^-1 from the matrix DD itself
    def Gq(X):
        """G(q) X for X of shape (4, dim) [spinor, transverse] -> same shape"""
        Y = X @ Hinv.T
        return -1j * sl(q) @ Y + Y @ T.DD.T
    def Dp(X, mom):
        return 1j * sl(mom) @ X + X @ T.DD.T
    spin = PR[:, 0].copy()                           # a right-handed spinor
    def vec(sp_, tr): return np.outer(sp_, tr)
    v0 = vec(spin, vac)
    # Feynman part: sum_mu gamma^mu E^dag G E gamma^mu + sum_a c_a E^dag G E c_a
    def EX(X): return X @ E.T
    def EdX(X): return X @ Ed.T
    S = sum(GAM[m] @ EdX(Gq(EX(GAM[m] @ v0))) for m in range(4)) + sum(EdX(Gq(EX(v0 @ T.cT[a].T))) @ T.cT[a].T for a in range(n))
    B1, F1 = T.Bj(1), T.Fj(1)
    def tint(f): return quad(f, 0, 60, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    ef = lambda t: (np.exp(-2 * w * t), 1 - np.exp(-2 * w * t))
    c0 = tint(lambda t: np.exp(-t * q2) * (2 + n * ef(t)[0]) * np.exp(-lam * ef(t)[1]))
    cB = tint(lambda t: np.exp(-t * q2) * (2 + n * ef(t)[0]) * (-ef(t)[1]**2 * lam) * np.exp(-lam * ef(t)[1]))
    cF = tint(lambda t: np.exp(-t * q2) * ef(t)[0] * np.exp(-lam * ef(t)[1]) * np.sqrt(2 * w) * (n + (3 + (n - 1) * ef(t)[0]) * ef(t)[1] * lam))
    report("<0|S|0>   vs i qslash int (2+nu) e^{-lam beta}", np.max(np.abs(S @ vac - 1j * sl(q) @ spin * c0)), 1e-9)
    report("<B_1|S|0> vs proper-time form", np.max(np.abs(S @ B1 - 1j * sl(q) @ spin * cB)), 1e-9)
    report("<F_1|S|0> vs proper-time form (no gamma matrix)", np.max(np.abs(S @ F1 - spin * cF)), 1e-9)
    # gauge part
    kc = sum(khat[a] * T.cT[a] for a in range(n))
    R = EX(-sl(k) @ v0 + v0 @ kc.T)                  # (K.V)(K)|0>,  K.V = (-kslash + khat.c) E
    GR = Gq(R)
    Sg = EdX(-sl(k) @ GR + GR @ kc.T)                # (K.V)(-K) G (K.V)(K)|0>
    Y = EdX(Gq(EX(Dp(v0, p))))
    rhs = 2 * Dp(v0, p) - (1j * sl(q) @ v0 + v0 @ T.DD.T + 1j * v0 @ kc.T) - Dp(Y, p)
    report("gauge part: (K.V) G (K.V)|0> = [2D(p) - E^dag D(q) E - D(p) E^dag G E D(p)]|0>", np.max(np.abs(Sg - rhs)), 1e-9)
    g0 = tint(lambda t: np.exp(-t * q2) * np.exp(-lam * ef(t)[1]))
    report("<0| D(p) E^dag G(q) E D(p) |0> = -i pslash qslash pslash int e^{-lam beta}", np.max(np.abs(Dp(Y, p) @ vac - (-1j) * sl(p) @ sl(q) @ sl(p) @ spin * g0)), 1e-9)
    # 4. level-resolved overlaps
    Ev = E @ vac
    P = lambda N: np.exp(-lam) * lam**N / factorial(N) if N >= 0 else 0.0
    d0 = dB = 0
    for N in range(0, 8):
        m = T.Ntot == N
        d0 = max(d0, abs(np.vdot(Ev[m], Ev[m]) - P(N)))
        dB = max(dB, abs(np.vdot((E @ B1)[m], Ev[m]) - (-lam) * (P(N) - 2 * P(N - 1) + P(N - 2))))
    report("level sums: Poisson, and <B_1|E^dag|N><N|E|0> = -lam (P_N - 2P_{N-1} + P_{N-2})", max(d0, dB), 1e-10)
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
