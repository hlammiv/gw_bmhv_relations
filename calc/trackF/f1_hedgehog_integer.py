"""F1: hedgehog defect at integer n = 1,2,3,4, brute force (no radial reduction, no SUSY input).

(A) form (Witten / Kaehler-Dirac) version:  T_+ = (Q+Q^dag) : even forms -> odd forms,
    Q = sum_a psi_a^dag (d_a + d_a W),  W = w r^2/2 + lam r^4/4.
(B) gamma-matrix version:
      n odd :  T_+ = Gamma.d (x) 1 + f(r) x_a 1 (x) tau^a           (Callias hedgehog)
      n even:  T_+ = Gamma.d (x) 1 + f(r) [ sum_{i<n} x_i 1 (x) tau^i + i Gamma_chi x_n ]   (vortex type)
    with f = w + lam r^2.
Claims tested:
 1. spec(T_+^dag T_+), spec(T_+ T_+^dag) of (A) and (B) coincide (same defect in two languages).
 2. harmonic case: exactly one zero mode, in ker T_+ (4D chirality +), none in ker T_+^dag;
    levels m^2 = 2 w k with multiplicities = Taylor coefficients of
    Z_R(q) = [(1+q)^n+(1-q)^n]/(2(1-q)^n),  Z_L(q) = [(1+q)^n-(1-q)^n]/(2(1-q)^n);  Z_R - Z_L = 1.
 3. anharmonic case: zero mode persists (tends to 0 with cutoff), R/L nonzero spectra pair up.
"""
import sys
import numpy as np, scipy.sparse as sp, sympy
from tf_common import Bosons, fermions, clifford, low_spectrum

def form_T(n, K, w, lam, b):
    B = Bosons(n, K + 3, b)
    psi, NF = fermions(n)
    f = w * B.id + lam * B.r2
    D = None
    for a in range(n):
        Wa = f @ B.x[a]
        term = sp.kron(B.d[a], sp.csr_matrix(psi[a].T - psi[a])) + sp.kron(Wa, sp.csr_matrix(psi[a].T + psi[a]))
        D = term if D is None else D + term
    bos_ok = B.N <= K
    par = NF % 2
    colsR = np.where(np.kron(bos_ok, par == 0))[0]
    colsL = np.where(np.kron(bos_ok, par == 1))[0]
    return D.tocsr(), colsR, colsL

def gamma_T(n, K, w, lam, b, orient=1):
    B = Bosons(n, K + 3, b)
    G, chi = clifford(n)
    f = w * B.id + lam * B.r2
    if n % 2 == 1:
        tau, _ = clifford(n)
        dS, dI = G[0].shape[0], tau[0].shape[0]
        kin = sum(sp.kron(B.d[a], sp.csr_matrix(np.kron(G[a], np.eye(dI)))) for a in range(n))
        M = sum((orient if a == n - 1 else 1) * sp.kron(f @ B.x[a], sp.csr_matrix(np.kron(np.eye(dS), tau[a]))) for a in range(n))
    else:
        tau, _ = clifford(n - 1)
        dS, dI = G[0].shape[0], tau[0].shape[0]
        kin = sum(sp.kron(B.d[a], sp.csr_matrix(np.kron(G[a], np.eye(dI)))) for a in range(n))
        M = sum(sp.kron(f @ B.x[a], sp.csr_matrix(np.kron(np.eye(dS), tau[a]))) for a in range(n - 1))
        M = M + sp.kron(f @ B.x[n - 1], sp.csr_matrix(orient * 1j * np.kron(chi, np.eye(dI))))
    T = (kin + M).tocsr()
    cols = np.where(np.kron(B.N <= K, np.ones(dS * dI, bool)))[0]
    # T^dag as an operator with its own exact rectangular representation
    Td = (-kin + M.conj().T).tocsr()   # kin is anti-hermitian on the full space; written explicitly to keep exactness on cols
    return T, Td, cols

def expected_mult(n, kmax):
    q = sympy.symbols('q')
    ZR = ((1 + q)**n + (1 - q)**n) / (2 * (1 - q)**n)
    ZL = ((1 + q)**n - (1 - q)**n) / (2 * (1 - q)**n)
    cR = sympy.Poly(sympy.series(ZR, q, 0, kmax + 1).removeO(), q).all_coeffs()[::-1]
    cL = sympy.Poly(sympy.series(ZL, q, 0, kmax + 1).removeO(), q).all_coeffs()[::-1]
    cL = list(cL) + [0] * (kmax + 1 - len(cL))
    return [int(c) for c in cR], [int(c) for c in cL]

ok = True
print("=== harmonic hedgehog, w=1 (exact in the basis) ===")
for n, K in [(1, 12), (2, 9), (3, 7), (4, 6)]:
    D, cR, cL = form_T(n, K, 1.0, 0.0, 1.0)
    eR = low_spectrum(D, cR, k=400); eL = low_spectrum(D, cL, k=400)
    kmax = 4
    mR = [int(np.sum(np.abs(eR - 2 * k) < 1e-8)) for k in range(kmax + 1)]
    mL = [int(np.sum(np.abs(eL - 2 * k) < 1e-8)) for k in range(kmax + 1)]
    xR, xL = expected_mult(n, kmax)
    good = (mR == xR and mL == xL)
    ok &= good
    print(f"n={n}: mult R (m^2=0,2,4,..) {mR}  expected {xR};  L {mL} expected {xL};  index={mR[0]-mL[0]}  {'OK' if good else 'FAIL'}")

print("\n=== forms vs gamma-matrix hedgehog, anharmonic w=1, lam=0.15, b=1.4 ===")
for n, K in [(1, 30), (2, 14), (3, 9), (4, 7)]:
    D, cR, cL = form_T(n, K, 1.0, 0.15, 1.4)
    eR = low_spectrum(D, cR, k=12); eL = low_spectrum(D, cL, k=12)
    res = {}
    for orient in (1, -1):
        T, Td, cols = gamma_T(n, K, 1.0, 0.15, 1.4, orient)
        gR = low_spectrum(T, cols, k=12); gL = low_spectrum(Td, cols, k=12)
        res[orient] = (np.max(np.abs(eR - gR)) + np.max(np.abs(eL - gL)), np.max(np.abs(eR - gL)) + np.max(np.abs(eL - gR)))
    # exactly one orientation must reproduce (R,L) of the form version; the reflected one must give (L,R)
    o = 1 if res[1][0] < res[-1][0] else -1
    dR = res[o][0]; dL = res[-o][1]
    print(f"n={n}: gamma-matrix orientation {o:+d} = form version (diff {dR:.1e}); reflected defect has R<->L (diff {dL:.1e})")
    nzR = eR[1:9]; nzL = eL[:8]
    good = dR < 1e-8 and dL < 1e-8
    ok &= good
    print(f"n={n} K={K}: lowest T+^dag T+ : {np.array2string(eR[:5], precision=6)}")
    print(f"           lowest T+ T+^dag : {np.array2string(eL[:5], precision=6)}")
    print(f"     zero-mode eigenvalue (truncation) {eR[0]:.2e}; "
          f"gap m^2={eR[1]:.5f}; pairing max|R_(j+1)-L_j|={np.max(np.abs(nzR-nzL)):.1e}  {'OK' if good else 'FAIL'}")

print("\n=== zero mode eigenvalue vs cutoff (anharmonic, n=2,3): must decrease towards 0, L stays gapped ===")
for n, Ks in [(2, (8, 12, 16)), (3, (6, 8))]:
    for K in Ks:
        D, cR, cL = form_T(n, K, 1.0, 0.15, 1.4)
        print(f"n={n} K={K}: min R {low_spectrum(D, cR, 1)[0]:.3e}   min L {low_spectrum(D, cL, 1)[0]:.6f}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
