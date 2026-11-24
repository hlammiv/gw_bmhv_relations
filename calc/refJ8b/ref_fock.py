"""refJ8b (referee, independent): explicit truncated-Fock check of the transverse arc factors used in J8b.

Own construction: per direction a boson (truncated) and a fermion mode; DD_a = sqrt(2w)(psi^+ a + psi a^+),
c_a = psi^+ - psi (from DD = c.d + X with a = (sqrt(w) x + d/sqrt(w))/sqrt2), E = exp(i k x), x = (a+a^+)/sqrt(2w).
Directions combined by Jordan-Wigner.  Computes
   W_EE(a,b) = Tr[E DD^a e^{-tA H} E^+ DD^b e^{-tB H}],  W_cc(a,b) = sum_c Tr[c_c E DD^a e^{-tA H} c_c E^+ DD^b e^{-tB H}]
for (a,b) in {(0,0),(1,1)} at n = 1 and n = 2 and compares with the closed forms (Lemma T of the worker note), which are
written out again here (not imported).
"""
import numpy as np
from scipy.linalg import expm

def ops(nb):
    a = np.diag(np.sqrt(np.arange(1, nb)), 1)
    return a

def build(n, nb, w):
    a1 = ops(nb); Ib = np.eye(nb)
    f = np.array([[0, 1], [0, 0]], float)   # psi: |1> -> |0>
    Zf = np.diag([1.0, -1.0]); If = np.eye(2)
    # single-direction space: boson (x) fermion
    A = []; PSI = []; X = []
    dims = [nb * 2] * n
    def embed(op, d, string):
        mats = []
        for e in range(n):
            if e == d:
                mats.append(op)
            elif e < d and string:
                mats.append(np.kron(Ib, Zf))
            else:
                mats.append(np.eye(2 * nb))
        out = mats[0]
        for m in mats[1:]:
            out = np.kron(out, m)
        return out
    for d in range(n):
        A.append(embed(np.kron(a1, If), d, False))
        PSI.append(embed(np.kron(Ib, f), d, True))
    return A, PSI

def W(n, nb, w, tA, tB, kh):
    A, PSI = build(n, nb, w)
    dim = A[0].shape[0]
    DD = np.zeros((dim, dim)); Hm = np.zeros((dim, dim))
    for d in range(n):
        a = A[d]; p = PSI[d]
        Dd = np.sqrt(2 * w) * (p.T @ a + p @ a.T)
        DD += Dd
        Hm += 2 * w * (a.T @ a + p.T @ p)
    xg = sum(kh[d] * (A[d] + A[d].T) / np.sqrt(2 * w) for d in range(n))
    E = expm(1j * xg); Ed = E.conj().T
    eA = expm(-tA * Hm); eB = expm(-tB * Hm)
    C = [PSI[d].T - PSI[d] for d in range(n)]
    out = {}
    for (aa, bb) in [(0, 0), (1, 1), (2, 0), (2, 2)]:
        MA = np.linalg.matrix_power(DD, aa) @ eA; MB = np.linalg.matrix_power(DD, bb) @ eB
        out[('EE', aa, bb)] = np.trace(E @ MA @ Ed @ MB)
        out[('cc', aa, bb)] = sum(np.trace(c @ E @ MA @ c @ Ed @ MB) for c in C)
    return out

def closed(n, w, tA, tB, lam):
    u = np.exp(-2 * w * tA); v = np.exp(-2 * w * tB)
    W0 = ((1 + u * v) / (1 - u * v)) ** n * np.exp(-lam * (1 - u) * (1 - v) / (1 - u * v))
    al = 4 * w * u * v / (1 - u ** 2 * v ** 2)
    be = 4 * w * u * v * (1 - u) * (1 - v) / ((1 - u * v) ** 2 * (1 + u * v))
    ga = -(u + v) / (1 + u * v)
    return {('EE', 0, 0): W0, ('EE', 1, 1): W0 * (n * al - lam * be),
            ('cc', 0, 0): W0 * n * ga, ('cc', 1, 1): W0 * (lam * be * (1 + (n - 1) * ga) - n * (n - 1) * al * ga)}

if __name__ == '__main__':
    ok = True
    for n, nb, w, pts in [(1, 90, 0.8, [(0.31, 0.55, [0.7]), (0.6, 0.23, [1.1])]),
                          (2, 18, 1.0, [(0.6, 0.8, [0.7, -0.4]), (0.9, 0.55, [0.5, 0.9])])]:
        for (tA, tB, kh) in pts:
            kh = kh[:n]; lam = sum(k * k for k in kh) / (2 * w)
            F = W(n, nb, w, tA, tB, kh); Cf = closed(n, w, tA, tB, lam)
            for key in Cf:
                rel = abs(F[key] - Cf[key]) / max(abs(Cf[key]), 1e-12)
                ok &= rel < 1e-5
                print(f'n={n} tA={tA} tB={tB} {key}: fock={F[key].real:+.10f}{F[key].imag:+.1e}i closed={Cf[key]:+.10f} rel={rel:.1e}')
            # derivative rule W(2,0) = -d/dtA W(0,0) (finite difference of the Fock trace)
            h = 1e-4
            Fp = W(n, nb, w, tA + h, tB, kh); Fm = W(n, nb, w, tA - h, tB, kh)
            for typ in ('EE', 'cc'):
                d = -(Fp[(typ, 0, 0)] - Fm[(typ, 0, 0)]) / (2 * h)
                rel = abs(d - F[(typ, 2, 0)]) / abs(F[(typ, 2, 0)])
                ok &= rel < 1e-5
                print(f'   {typ}(2,0) vs -dtA {typ}(0,0): {F[(typ,2,0)].real:+.8f} {d.real:+.8f} rel={rel:.1e}')
    print('ALL OK' if ok else 'FAIL')
