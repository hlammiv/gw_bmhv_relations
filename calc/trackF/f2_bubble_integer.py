"""F2: scalar bubble m(r) = c r^2 - m0 (negative inside r0=sqrt(m0/c), positive outside), T_+ = Gamma.d + m(r).

Brute force in a Cartesian oscillator basis for n=1,2,3 (n=4 with a smaller cutoff), compared with the
radial reduction (tf_radial.HTT_bubble; sector kappa = l+(n-1)/2, multiplicity N_n * C(l+n-2,l)).
Claims tested:
 1. spec(T_+^dag T_+) = spec(T_+ T_+^dag): the spectrum is vector-like, no net chirality, for every n.
 2. no zero mode for n >= 2; for n=1 a pair split only by tunnelling (wall-antiwall).
 3. the radial reduction with multiplicities N_n C(l+n-2,l) reproduces the brute-force spectrum.
 4. thin-wall estimate of the lowest masses: m ~ (l+(n-1)/2)/r0.
"""
import sys
import numpy as np, scipy.sparse as sp
from tf_common import Bosons, clifford, low_spectrum
from tf_radial import HTT_bubble, eig_sorted, binom_poly

c, m0, b = 1.0, 4.0, 2.0
r0 = np.sqrt(m0 / c)
ok = True
for n, K in [(1, 60), (2, 30), (3, 24), (4, 14)]:
    B = Bosons(n, K + 2, b)
    G, _ = clifford(n)
    dS = G[0].shape[0]
    kin = sum(sp.kron(B.d[a], sp.csr_matrix(G[a])) for a in range(n))
    M = sp.kron(c * B.r2 - m0 * B.id, sp.identity(dS))
    T = (kin + M).tocsr(); Td = (-kin + M).tocsr()
    cols = np.where(np.kron(B.N <= K, np.ones(dS, bool)))[0]
    nk = 14
    eR = low_spectrum(T, cols, nk); eL = low_spectrum(Td, cols, nk)
    # radial prediction
    pred = []
    for l in range(0, 8):
        if n == 1 and l > 0: break
        mult = int(round(dS * binom_poly(n - 2, l)))
        ev = eig_sorted(HTT_bubble(l, float(n), c, m0, b, N=70)).real[:(16 if n == 1 else 8)]
        for e in ev: pred += [e] * mult
    pred = np.sort(pred)[:nk]
    tol = {1: 1e-6, 2: 1e-6, 3: 1e-4, 4: 3e-3}[n]
    d_vec = np.max(np.abs(eR - eL)); d_rad = np.max(np.abs(eR - pred) / (1 + pred))
    good = d_vec < 1e-7 and d_rad < tol and np.all(eR > pred - 1e-6)
    ok &= good
    print(f"n={n} K={K} spinor dim {dS}")
    print("   brute T^dag T :", np.array2string(eR[:10], precision=5))
    print("   radial pred.  :", np.array2string(pred[:10], precision=5))
    print(f"   max|spec(T^dag T)-spec(T T^dag)| = {d_vec:.1e};  rel. dev. from radial = {d_rad:.1e} (tol {tol:.0e}; brute force is variational, cutoff-limited for n=3,4)  {'OK' if good else 'FAIL'}")
    kap = [(l + (n - 1) / 2) for l in range(3)]
    print("   lowest masses sqrt(m^2):", np.array2string(np.sqrt(np.abs(np.unique(np.round(eR[:10], 6))[:3])), precision=4),
          " thin-wall (l+(n-1)/2)/r0:", np.array2string(np.array(kap) / r0, precision=4))
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
