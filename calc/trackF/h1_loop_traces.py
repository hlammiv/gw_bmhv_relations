"""H1: fermion loop with two bulk-photon vertices: non-diagonal transverse traces, brute force at n = 1, 2.

Harmonic hedgehog, DD = Q + Q^dag, H = DD^2 = 2w(N_B+N_F), E = exp(i khat.x), E' = exp(i khat'.x), e_i = exp(-t_i H),
q = exp(-2wT), u_i = exp(-2w t_i), T = t1+t2, kappa = khat/sqrt(2w).
Closed forms claimed (note Sec. 6):
  T0  = Tr[E e1 E'^dag e2]                 = coth^n(wT) exp(-Q),
        Q = [(khat^2+khat'^2)(1+q) - 2 khat.khat'(u1+u2)] / (4w(1-q))                       (referee r3; rechecked)
  Str = Tr[(-1)^F E e1 E'^dag e2]          = exp(-Q)                                        (n-independent)
  T1  = Tr[E DD e1 E'^dag DD e2]           = T0 * (2wq/(1+q)) * { 2n/(1-q) + [2(u1+u2) kap.kap' - (1+q)(kap^2+kap'^2)]/(1-q)^2 }
  khat.U1 = khat_a Tr[c_a E DD e1 E'^dag e2] = -i (T1 + d/dt1 T0)
  khat.U2 = khat_a Tr[c_a E e1 E'^dag DD e2] = +i (T1 + d/dt2 T0)
 (the last two are the ingredients of the bulk Ward identity K_M Pi^{MN} = 0, which then reduces to a total T-derivative.)
Also: the full constrained spinor x transverse trace of the loop numerator against its reduction to T0, T1, Str.
All traces are heat-kernel weighted, so the oscillator truncation is exponentially harmless.
"""
import sys
import numpy as np
from scipy.linalg import expm
from tf_common import Bosons, fermions

def closed(n, w, kh, khp, t1, t2):
    T = t1 + t2; q = np.exp(-2 * w * T); u1 = np.exp(-2 * w * t1); u2 = np.exp(-2 * w * t2)
    Q = ((kh @ kh + khp @ khp) * (1 + q) - 2 * (kh @ khp) * (u1 + u2)) / (4 * w * (1 - q))
    T0 = ((1 + q) / (1 - q))**n * np.exp(-Q)
    ka, kb = kh / np.sqrt(2 * w), khp / np.sqrt(2 * w)
    T1 = T0 * (2 * w * q / (1 + q)) * (2 * n / (1 - q) + (2 * (u1 + u2) * (ka @ kb) - (1 + q) * (ka @ ka + kb @ kb)) / (1 - q)**2)
    return T0, np.exp(-Q), T1

ok = True; w = 0.8
rng = np.random.default_rng(3)
for n, KB, kh, khp in [(1, 90, np.array([0.9]), np.array([-0.6])), (2, 26, np.array([0.7, 0.3]), np.array([-0.2, 0.8]))]:
    B = Bosons(n, KB, w); psi, NF = fermions(n); dF = 2**n; dB = B.dim
    c = [p.T - p for p in psi]; h = [p.T + p for p in psi]
    DD = sum(np.kron(B.d[a].toarray(), c[a]) + np.kron(w * B.x[a].toarray(), h[a]) for a in range(n))
    Hd = 2 * w * (np.kron(B.N, np.ones(dF)) + np.kron(np.ones(dB), NF))          # exact diagonal H
    sgn = np.kron(np.ones(dB), (-1.0)**NF)
    E = np.kron(expm(1j * sum(kh[a] * B.x[a].toarray() for a in range(n))), np.eye(dF))
    Ep = np.kron(expm(1j * sum(khp[a] * B.x[a].toarray() for a in range(n))), np.eye(dF))
    kc = sum(kh[a] * np.kron(np.eye(dB), c[a]) for a in range(n))
    dev = np.zeros(6)
    for t1, t2 in [(0.9, 0.5), (0.35, 1.3), (0.6, 0.6)]:
        e1 = np.exp(-t1 * Hd); e2 = np.exp(-t2 * Hd)
        A = E * e1[None, :]; Bm = Ep.conj().T * e2[None, :]                       # E e1 ,  E'^dag e2
        T0b = np.trace(A @ Bm); Strb = np.trace((sgn[:, None] * A) @ Bm)
        T1b = np.trace((E @ DD) * e1[None, :] @ (Ep.conj().T @ DD) * e2[None, :])
        U1 = np.trace(kc @ (E @ DD) * e1[None, :] @ Bm); U2 = np.trace(kc @ A @ (Ep.conj().T @ DD) * e2[None, :])
        T0, St, T1 = closed(n, w, kh, khp, t1, t2)
        hh = 1e-5
        d1 = (closed(n, w, kh, khp, t1 + hh, t2)[0] - closed(n, w, kh, khp, t1 - hh, t2)[0]) / (2 * hh)
        d2 = (closed(n, w, kh, khp, t1, t2 + hh)[0] - closed(n, w, kh, khp, t1, t2 - hh)[0]) / (2 * hh)
        dev = np.maximum(dev, [abs(T0b / T0 - 1), abs(Strb / St - 1), abs(T1b / T1 - 1),
                               abs(U1 - (-1j) * (T1 + d1)) / abs(T1), abs(U2 - 1j * (T1 + d2)) / abs(T1), 0])
    # full loop numerator on the constrained space, one sample point (smaller oscillator cutoff: 4 x larger matrices)
    KBs = 60 if n == 1 else 14
    B = Bosons(n, KBs, w); dB = B.dim
    DD = sum(np.kron(B.d[a].toarray(), c[a]) + np.kron(w * B.x[a].toarray(), h[a]) for a in range(n))
    Hd = 2 * w * (np.kron(B.N, np.ones(dF)) + np.kron(np.ones(dB), NF)); sgn = np.kron(np.ones(dB), (-1.0)**NF)
    E = np.kron(expm(1j * sum(kh[a] * B.x[a].toarray() for a in range(n))), np.eye(dF))
    Ep = np.kron(expm(1j * sum(khp[a] * B.x[a].toarray() for a in range(n))), np.eye(dF))
    s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
    offd = lambda a, b: np.block([[np.zeros((2, 2)), a], [b, np.zeros((2, 2))]])
    gam = [offd(-1j * s, 1j * s) for s in (sx, sy, sz)] + [offd(s0, s0)]; g5 = np.diag([1., 1., -1., -1.]).astype(complex)
    sl = lambda v: sum(v[m] * gam[m] for m in range(4))
    l = np.array([0.3, -0.4, 0.2, 0.5]); k = np.array([0.2, 0.6, -0.3, 0.1]); t1, t2 = 1.0, 0.9
    e1 = np.exp(-t1 * Hd); e2 = np.exp(-t2 * Hd); IT = np.eye(len(Hd))
    N1 = -1j * np.kron(sl(l), IT) + np.kron(np.eye(4), DD); N2 = -1j * np.kron(sl(l + k), IT) + np.kron(np.eye(4), DD)
    pc = (1 + np.kron(np.diag(g5).real, sgn)) / 2                                  # constraint projector (diagonal)
    T0, St, T1 = closed(n, w, kh, khp, t1, t2)
    R1 = N1 * np.kron(np.ones(4), e1)[None, :]; R2 = N2 * np.kron(np.ones(4), e2)[None, :]
    dl = 0
    for mu, nu in [(0, 0), (0, 1), (2, 3), (3, 3), (1, 2)]:
        M = (np.kron(gam[mu], E) @ R1) @ (np.kron(gam[nu], Ep.conj().T) @ R2)
        brute = np.sum(pc * np.diag(M))
        even = 0.5 * (-np.trace(gam[mu] @ sl(l) @ gam[nu] @ sl(l + k)) * T0 + 4 * (mu == nu) * T1)
        odd = 0.5 * (-np.trace(g5 @ gam[mu] @ sl(l) @ gam[nu] @ sl(l + k)) * St)
        dl = max(dl, abs(brute - even - odd) / abs(T0))
    dev[5] = dl
    good = np.all(dev < [1e-9, 1e-9, 1e-9, 1e-6, 1e-6, 1e-7]); ok &= bool(good)
    print(f"n={n}: T0 {dev[0]:.1e}  Str {dev[1]:.1e}  T1 {dev[2]:.1e}  khat.U1 {dev[3]:.1e}  khat.U2 {dev[4]:.1e}  full spinor trace (even+odd) {dev[5]:.1e}  {'OK' if good else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
