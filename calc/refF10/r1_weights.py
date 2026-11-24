"""refF10 / r1: referee check of Track F8 S2 (even arc weights), own Fock / Jordan-Wigner code.

Own conventions (deliberately different from calc/trackF8): fermions are placed FIRST in the tensor product, JW strings
run from the last fermion down, the displacement E(khat) is built from the eigen-decomposition of x (not expm).
Tests
 (a) W_EE = Tr[E u^N E^dag v^N], W_cc = sum_a Tr[c_a E u^N c_a E^dag v^N] (full, ungraded trace = gamma5-even part)
     against the closed forms at n = 1, 2 (several khat, u, v).
 (b) factorization check: the n=2 brute-force trace equals the product of single-direction traces.
 (c) Taylor coefficients w_NM of the closed form (polydisk FFT) for non-integer n: partial sums over squares N,M <= L,
     sum |w_NM|, and comparison with the Abel limit W(1,1) = 0 (Re n < 0).  This decides whether the 'sum of level-pair
     weights' is an absolutely convergent, conditionally convergent, or only Abel sum.
"""
import sys
import numpy as np

ok = True
def check(name, val, ref, tol):
    global ok
    good = abs(val - ref) <= tol * max(1.0, abs(ref)); ok &= good
    print(f"   {name}: {val:+.12e} vs {ref:+.12e}  {'PASS' if good else 'FAIL'}", flush=True)

def fock(n, Nb, w):
    I2 = np.eye(2); Zs = np.diag([1.0, -1.0]); f = np.array([[0.0, 1.0], [0.0, 0.0]])
    Ib = np.eye(Nb); a = np.diag(np.sqrt(np.arange(1.0, Nb)), 1)
    def K(ms):
        out = np.array([[1.0]])
        for m in ms: out = np.kron(out, m)
        return out
    # fermions first; JW string on fermions with larger index (different from worker's choice)
    psi = [K([Zs if c > b else (f if c == b else I2) for c in range(n)] + [Ib] * n) for b in range(n)]
    A = [K([I2] * n + [a if c == b else Ib for c in range(n)]) for b in range(n)]
    # anticommutation sanity
    for b in range(n):
        for c in range(n):
            ac = psi[b] @ psi[c].T + psi[c].T @ psi[b]
            assert np.allclose(ac, np.eye(ac.shape[0]) * (b == c))
    Nop = sum(p.T @ p for p in psi) + sum(x.T @ x for x in A)
    xs = (a + a.T) / np.sqrt(2 * w)
    ev, U = np.linalg.eigh(xs)
    return psi, A, np.round(np.diag(Nop)).astype(int), (ev, U), Nb

def disp(kvec, n, Nb, eig):
    ev, U = eig
    E = np.eye(2**n)
    for b in range(n):
        Eb = (U * np.exp(1j * kvec[b] * ev)) @ U.T
        E = np.kron(E, Eb)
    return E

w = 1.0
print("(a,b) closed forms vs own Fock/JW traces")
rng = np.random.default_rng(12345)
for n, Nb in ((1, 80), (2, 26)):
    psi, A, Nd, eig, Nb = fock(n, Nb, w)
    c = [p.T - p for p in psi]
    for trial in range(4):
        kh = rng.normal(size=n) * 0.9
        u, v = rng.uniform(0.1, 0.55, 2)
        E = disp(kh, n, Nb, eig); Ed = E.conj().T
        Uu = np.diag(u**Nd); Vv = np.diag(v**Nd)
        lam = kh @ kh / (2 * w)
        g = np.exp(-lam * (1 - u) * (1 - v) / (1 - u * v))
        WEE = np.trace(E @ Uu @ Ed @ Vv)
        Wcc = sum(np.trace(ca @ E @ Uu @ ca @ Ed @ Vv) for ca in c)
        cfEE = ((1 + u * v) / (1 - u * v))**n * g
        cfcc = -n * (u + v) * (1 + u * v)**(n - 1) / (1 - u * v)**n * g
        print(f"  n={n} khat={np.round(kh,3)} u={u:.3f} v={v:.3f}  |Im WEE|={abs(WEE.imag):.1e} |Im Wcc|={abs(Wcc.imag):.1e}")
        check("W_EE / closed", WEE.real / cfEE, 1.0, 1e-10)
        check("W_cc / closed", Wcc.real / cfcc, 1.0, 1e-10)
        if n == 2:
            # (b) factorization into single-direction traces
            ps1, A1, Nd1, eig1, _ = fock(1, Nb, w)
            def one(kb, cc):
                E1 = disp([kb], 1, Nb, eig1); U1 = np.diag(u**Nd1); V1 = np.diag(v**Nd1)
                c1 = ps1[0].T - ps1[0]
                if cc: return np.trace(c1 @ E1 @ U1 @ c1 @ E1.conj().T @ V1)
                return np.trace(E1 @ U1 @ E1.conj().T @ V1)
            fac = one(kh[0], False) * one(kh[1], False)
            check("n=2 W_EE = product of 1-direction traces", (WEE / fac).real, 1.0, 1e-10)
            fac_cc = one(kh[0], True) * one(kh[1], False) + one(kh[0], False) * one(kh[1], True)
            check("n=2 W_cc = sum_a (cc in a) x (EE in other)", (Wcc / fac_cc).real, 1.0, 1e-10)

print("\n(c) level-pair weights w_NM of the closed form, non-integer n (polydisk FFT, r = 0.99, M = 2048)")
def coeffs(Wfun, L, r=0.99, M=2048):
    th = 2 * np.pi * np.arange(M) / M
    z = r * np.exp(1j * th)
    out = np.zeros((L + 1, L + 1))
    # row-by-row 2D FFT in blocks to limit memory
    G = Wfun(z[:, None], z[None, :])
    C = np.fft.fft2(G) / M**2
    N = np.arange(L + 1)
    out = (C[:L + 1, :L + 1].real) * (r ** (-(N[:, None] + N[None, :])))
    return out

for n in (-0.5, -0.2):
    for lam in (0.0, 1.0, 4.0):
        WEE = lambda u, v: np.exp(n * (np.log1p(u * v) - np.log1p(-u * v)) - lam * (1 - u) * (1 - v) / (1 - u * v))
        Wcc = lambda u, v: -n * (u + v) * np.exp((n - 1) * np.log1p(u * v) - n * np.log1p(-u * v)
                                                - lam * (1 - u) * (1 - v) / (1 - u * v))
        for name, Wf in (("EE", WEE), ("cc", Wcc)):
            L = 400
            wNM = coeffs(Wf, L)
            # FFT accuracy control: reconstruct W at a test point inside the disk
            ut, vt = 0.5, 0.3
            rec = np.sum(wNM * (ut ** np.arange(L + 1))[:, None] * (vt ** np.arange(L + 1))[None, :])
            err = abs(rec - Wf(ut, vt))
            parts = []
            for Lc in (25, 50, 100, 200, 400):
                parts.append((Lc, wNM[:Lc + 1, :Lc + 1].sum(), np.abs(wNM[:Lc + 1, :Lc + 1]).sum()))
            print(f"  n={n:+.1f} lam={lam:.1f} {name}: FFT recon err {err:.1e};  w00={wNM[0,0]:+.4f}")
            for Lc, s, sa in parts:
                print(f"      L={Lc:4d}: sum_(N,M<=L) w = {s:+.6f}   sum |w| = {sa:.6f}   L^n = {Lc**n:.4f}")
            if name == "EE":
                # expected partial-sum decay: ~ const * L^n (n<0) -> 0, i.e. convergent to the Abel value 0
                s200, s400 = parts[3][1], parts[4][1]
                ratio = s400 / s200
                print(f"      ratio S(400)/S(200) = {ratio:.4f}  (2^n = {2**n:.4f})")
                ok &= abs(s400) < abs(parts[1][1])   # L=400 vs L=50 (L=25 is a parity zero at lam=0)
print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
