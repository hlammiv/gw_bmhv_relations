"""G1: photon in 4+n dimensions, charged hedgehog tower, external zero mode.  Brute force at integer n = 1, 2.

Operator (harmonic hedgehog, W = w r^2/2) on  (4D spinor) x (forms) x (oscillators):
    D(q) = i qslash x 1 + 1 x DD,    DD = Q + Q^dag = sum_a [ d_a c_a + w x_a (psi_a^dag + psi_a) ],  c_a = psi_a^dag - psi_a,
with the constraint gamma5 (-1)^F = +1 on the field.  Minimal coupling d_M -> d_M - i e A_M gives the vertices
    V^mu(K) = gamma^mu E(khat),   V^a(K) = c_a E(khat),   E(khat) = exp(i khat.xhat)        (K = (k, khat)).
Everything below is done with explicit finite matrices (no closed forms inside the brute-force side).

Claims tested:
 1. form factors: sum over the level-N multiplet of |<N|E(khat)|0>|^2 = Poisson(N; lambda = khat^2/2w), independent of n
    and of the direction of khat; same for the 1-form states c_a E|0> at level N+1.
 2. self-energy integrand on the zero mode, Feynman gauge:
       sum_M <0| V_M(-K) G(q) V_M(K) |0> = -(-i qslash) sum_N P_N [ 2/(q^2+2wN) + n/(q^2+2w(N+1)) ]       (R-projected)
    (sign and weight of the transverse-polarisation term are the non-trivial part).
 3. vertex integrand for an external 4D photon at zero momentum (insertion i gamma^mu, level-diagonal):
       closed form  -(i) sum_N P_N { 2[-qslash g^mu qslash + 2wN g^mu]/(q^2+2wN)^2 + n[-qslash g^mu qslash + 2w(N+1) g^mu]/(q^2+2w(N+1))^2 }
    and the Ward identity  Lambda^mu = -d Sigma/d p_mu  at the integrand level, general covariant gauge xi.
 4. transverse gauge covariance at tree level:  D(q+k) E - E D(q) = i (kslash + khat.c) E   on low states.
"""
import sys
import numpy as np, scipy.sparse as sp
from scipy.linalg import expm
from math import factorial
from tf_common import Bosons, fermions

# 4D euclidean gammas, chiral basis
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
def offd(a, b): return np.block([[np.zeros((2, 2)), a], [b, np.zeros((2, 2))]])
gam = [offd(-1j * s, 1j * s) for s in (sx, sy, sz)] + [offd(s0, s0)]
g5 = np.diag([1., 1., -1., -1.]).astype(complex)
for a in range(4):
    for b in range(4):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * np.eye(4))
    assert np.allclose(gam[a] @ g5 + g5 @ gam[a], 0) and np.allclose(gam[a], gam[a].conj().T)
PR = (np.eye(4) + g5) / 2
sl = lambda v: sum(v[m] * gam[m] for m in range(4))

def setup(n, KB, w):
    B = Bosons(n, KB, w)             # basis frequency = w: Fock states are the levels
    psi, NF = fermions(n)
    c = [p.T - p for p in psi]; h = [p.T + p for p in psi]
    dF = 2**n
    DD = sum(np.kron(B.d[a].toarray(), c[a]) + np.kron(w * B.x[a].toarray(), h[a]) for a in range(n))
    return B, psi, NF, c, DD, dF

ok = True
w = 1.3
for n, KB, khat in [(1, 70, np.array([1.1])), (2, 15, np.array([0.9, -0.5]))]:
    B, psi, NF, c, DD, dF = setup(n, KB, w)
    dB = B.dim; dT = dB * dF
    E_b = expm(1j * sum(khat[a] * B.x[a].toarray() for a in range(n)))
    E = np.kron(E_b, np.eye(dF)); Ei = E.conj().T
    lam = khat @ khat / (2 * w)
    vac_b = np.zeros(dB); vac_b[B.index[tuple([0] * n)]] = 1
    f0 = np.zeros(dF); f0[np.where(NF == 0)[0][0]] = 1
    vac = np.kron(vac_b, f0)
    # 1. form factors
    amp = E_b @ vac_b
    wN = np.array([np.sum(np.abs(amp[B.N == N])**2) for N in range(8)])
    pois = np.array([np.exp(-lam) * lam**N / factorial(N) for N in range(8)])
    d1 = np.max(np.abs(wN - pois))
    # 1-form states: c_a E |0>, energy operator DD^2 = 2w(N_B+N_F)
    H = DD @ DD
    e1 = 0
    for a in range(n):
        st = np.kron(np.eye(dB), c[a]) @ (E @ vac)
        for t in (0.2, 0.7):
            lhs = st.conj() @ expm(-t * H) @ st
            rhs = np.exp(-2 * w * t) * np.exp(-lam * (1 - np.exp(-2 * w * t)))
            e1 = max(e1, abs(lhs - rhs))
    good = d1 < 1e-10 and e1 < 1e-9; ok &= good
    print(f"n={n}: Poisson form factors max dev {d1:.1e} (lambda={lam:.3f}); 1-form level N+1 heat-kernel check {e1:.1e}  {'OK' if good else 'FAIL'}")

    # full operators on spinor x transverse (never inverted explicitly: LU solves on the few needed columns)
    from scipy.linalg import lu_factor, lu_solve
    I4 = np.eye(4); IT = np.eye(dT)
    Dop = lambda q: 1j * np.kron(sl(q), IT) + np.kron(I4, DD)
    cT = [np.kron(np.eye(dB), c[a]) for a in range(n)]
    Evac = E @ vac
    # V_M(K)|0>  and  V_M(-K)^dag|0>  as (4 dT) x 4 blocks with the spinor index open
    RM = [np.kron(gam[m], Evac.reshape(-1, 1)) for m in range(4)] + [np.kron(I4, (cT[a] @ Evac).reshape(-1, 1)) for a in range(n)]
    LM = [np.kron(gam[m].conj().T, Evac.reshape(-1, 1)) for m in range(4)] + [np.kron(I4, (cT[a].conj().T @ Evac).reshape(-1, 1)) for a in range(n)]
    # (V_M(-K) = Gamma_M E^dag, so <0|V_M(-K) = (E Gamma_M^dag |0>)^dag ; c_a commutes with E)
    p = np.array([0.3, -0.2, 0.5, 0.4]); k = np.array([0.25, 0.1, -0.3, 0.2]); q = p - k
    Kvec = np.concatenate([k, khat]); K2 = Kvec @ Kvec
    KR = sum(Kvec[M] * RM[M] for M in range(4 + n)); KL = sum(Kvec[M] * LM[M] for M in range(4 + n))
    _lu = {}
    def solveD(qq, X):
        key = tuple(np.round(qq, 12))
        if key not in _lu:
            _lu.clear(); _lu[key] = lu_factor(Dop(qq))
        return lu_solve(_lu[key], X)
    def sig_integrand(pp, xi):
        out = sum(LM[M].conj().T @ solveD(pp - k, RM[M]) for M in range(4 + n))
        if xi != 1:
            out = out - (1 - xi) * KL.conj().T @ solveD(pp - k, KR) / K2
        return out
    def lam_integrand(mu, xi):
        ins = lambda X: solveD(q, 1j * np.kron(gam[mu], IT) @ solveD(q, X))
        out = sum(LM[M].conj().T @ ins(RM[M]) for M in range(4 + n))
        if xi != 1:
            out = out - (1 - xi) * KL.conj().T @ ins(KR) / K2
        return out
    q2 = q @ q
    P = [np.exp(-lam) * lam**N / factorial(N) for N in range(60)]
    S0 = sum(P[N] / (q2 + 2 * w * N) for N in range(60)); S1 = sum(P[N] / (q2 + 2 * w * (N + 1)) for N in range(60))
    closed = -(-1j * sl(q)) * (2 * S0 + n * S1)
    brute = sig_integrand(p, 1.0)
    d2 = np.max(np.abs((brute - closed) @ PR))
    # 3. vertex integrand closed form (Feynman) and Ward identity (xi = 1, 0, 3)
    d3 = 0; d4 = 0
    for mu in range(4):
        cl = np.zeros((4, 4), complex)
        for N in range(60):
            for mult, m2 in ((2, 2 * w * N), (n, 2 * w * (N + 1))):
                cl += -1j * P[N] * mult * (-sl(q) @ gam[mu] @ sl(q) + m2 * gam[mu]) / (q2 + m2)**2
        d3 = max(d3, np.max(np.abs((lam_integrand(mu, 1.0) - cl) @ PR)))
        hstep = 1e-5; e = np.zeros(4); e[mu] = hstep; xis = (1.0, 0.0, 3.0)
        sp_ = [sig_integrand(p + e, xi) for xi in xis]; sm_ = [sig_integrand(p - e, xi) for xi in xis]
        for i, xi in enumerate(xis):
            d4 = max(d4, np.max(np.abs((lam_integrand(mu, xi) + (sp_[i] - sm_[i]) / (2 * hstep)) @ PR)))
    # chirality: the R-projected integrand has no gamma5-commuting (mass-like) part
    chir = np.max(np.abs(PR @ brute @ PR))
    good = d2 < 1e-9 and d3 < 1e-9 and d4 < 1e-7 and chir < 1e-10; ok &= good
    print(f"     self-energy integrand vs closed form {d2:.1e};  vertex integrand vs closed form {d3:.1e};")
    print(f"     Ward identity Lambda^mu + dSigma/dp_mu (xi=1,0,3) {d4:.1e};  mass-like part P_R Sigma P_R {chir:.1e}  {'OK' if good else 'FAIL'}")
    # 4. transverse gauge covariance on low states (columns with N_B <= 1; limited by the truncation of exp(i khat x))
    low = np.where(np.kron(np.ones(4, bool), np.kron(B.N <= 1, np.ones(dF, bool))))[0]
    Ecols = np.kron(I4, E)[:, low]; Icols = np.eye(4 * dT)[:, low]
    lhs = Dop(q + k) @ Ecols - np.kron(I4, E) @ (Dop(q) @ Icols)
    rhs = (1j * np.kron(sl(k), IT) + 1j * np.kron(I4, sum(khat[a] * cT[a] for a in range(n)))) @ Ecols
    d5 = np.max(np.abs(lhs - rhs))
    good = d5 < 1e-7; ok &= good
    print(f"     [D, exp(iKX)] = i (kslash + khat.c) exp(iKX) on low levels: {d5:.1e}  {'OK' if good else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
