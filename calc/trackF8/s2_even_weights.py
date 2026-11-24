"""S2 (Track F8): gamma5-EVEN transverse arc factors at K-hat = 0 (two-loop photon self-energy at fixed internal K).

In the two-loop photon self-energy with 4D external photons (khat_e = 0) the fermion loop at fixed internal bulk photon
K = (k, khat) has two arcs between the photon ends (F7 Lemma 1).  Its even part is (1/2) tr_4 x Tr (full Fock trace;
F7's odd part used Str).  Closed forms (u = e^{-2 w t_A}, v = e^{-2 w t_B}, lam = khat^2/2w), derived in the note:
   W_EE = Tr[E(khat) u^N E(-khat) v^N]               = ((1+uv)/(1-uv))^n exp[-lam (1-u)(1-v)/(1-uv)],
   W_cc = sum_a Tr[c_a E(khat) u^N c_a E(-khat) v^N] = -n (u+v) (1+uv)^(n-1) (1-uv)^(-n) exp[-lam (1-u)(1-v)/(1-uv)],
N = N_B + N_F (the grading (-1)^F would give F7's W_EE^odd and W_cc^odd = n(v-u)/(1-uv) W_EE^odd up to F7's sign
convention).  Consequence used in the note: the sum of all level-pair weights of the mass-independent leading term
of the fixed-K loop is the Abel limit t_A, t_B -> 0, W ~ (w T)^(-n) -> 0 for Re n < 0 (the even PV condition),
while F7's odd weights tend to 1 (the index).  This is the mechanism that kills the per-level-pair surface term.
Tests: (a) closed forms vs explicit truncated Fock traces at n = 1, 2 (Jordan-Wigner); (b) T -> 0 scaling.
"""
import sys
import numpy as np
from scipy.linalg import expm

ok = True
def check(name, val, ref, tol):
    global ok
    good = abs(val - ref) <= tol * max(1.0, abs(ref)); ok &= good
    print(f"   {name}: {val:+.12f} vs {ref:+.12f}  {'OK' if good else 'FAIL'}")

def ops(n, Nb):
    a1 = np.diag(np.sqrt(np.arange(1, Nb)), 1); Ib = np.eye(Nb)
    f = np.array([[0., 1.], [0., 0.]]); Z = np.diag([1., -1.]); If = np.eye(2)
    def kl(lst):
        out = lst[0]
        for m in lst[1:]: out = np.kron(out, m)
        return out
    A = [kl([a1 if c == b else Ib for c in range(n)] + [If] * n) for b in range(n)]
    P = [kl([Ib] * n + [Z if c < b else (f if c == b else If) for c in range(n)]) for b in range(n)]
    N = sum(x.T @ x for x in A) + sum(x.T @ x for x in P)
    par = np.diag((-1.0)**np.round(sum(x.T @ x for x in P).diagonal()))
    return A, P, np.round(N.diagonal()), par

w = 1.0
for n, Nb in ((1, 60), (2, 22)):
    A, P, Nd, par = ops(n, Nb)
    rng = np.random.default_rng(n)
    for trial in range(3):
        kh = rng.normal(size=n) * 0.8; u, v = rng.uniform(0.15, 0.6, 2)
        a1 = np.diag(np.sqrt(np.arange(1, Nb)), 1); x1 = (a1 + a1.T) / np.sqrt(2 * w)
        E = np.eye(1)
        for b in range(n): E = np.kron(E, expm(1j * kh[b] * x1))     # bosons first, as in ops()
        E = np.kron(E, np.eye(2**n)); Ed = E.conj().T
        U = np.diag(u**Nd); V = np.diag(v**Nd)
        lam = kh @ kh / (2 * w); g = np.exp(-lam * (1 - u) * (1 - v) / (1 - u * v))
        WEE = np.trace(E @ U @ Ed @ V); cfEE = ((1 + u * v) / (1 - u * v))**n * g
        c = [P[b].T - P[b] for b in range(n)]
        Wcc = sum(np.trace(c[a] @ E @ U @ c[a] @ Ed @ V) for a in range(n))
        cfcc = -n * (u + v) * (1 + u * v)**(n - 1) * (1 - u * v)**(-n) * g
        # odd (graded) versions, for comparison with F7
        WEEo = np.trace(par @ E @ U @ Ed @ V); cfEEo = g
        Wcco = sum(np.trace(par @ c[a] @ E @ U @ c[a] @ Ed @ V) for a in range(n))
        print(f" n={n}, khat={np.round(kh,3)}, u={u:.3f}, v={v:.3f}")
        check("W_EE even / closed form", (WEE / cfEE).real, 1.0, 1e-10)
        check("W_cc even / closed form", (Wcc / cfcc).real, 1.0, 1e-10)
        check("W_EE odd (Str) / exp[...] (F7)", (WEEo / cfEEo).real, 1.0, 1e-10)
        check("|W_cc odd| / [n|v-u|/(1-uv) W_EE odd] (F7, modulus)", abs(Wcco) / (n * abs(v - u) / (1 - u * v) * g), 1.0, 1e-10)

print("\n(b) T -> 0 (t_A = x T, t_B = (1-x) T): (wT)^n W_EE -> 1 and W_EE -> 0 for n < 0; odd W_EE -> 1")
for n in (-0.5, -0.1, 0.3):
    for T in (1e-2, 1e-4, 1e-6):
        x = 0.37; u = np.exp(-2 * w * x * T); v = np.exp(-2 * w * (1 - x) * T); lam = 1.3
        g = np.exp(-lam * (1 - u) * (1 - v) / (1 - u * v))
        WEE = ((1 + u * v) / (1 - u * v))**n * g
        print(f"   n={n:+.1f} T={T:.0e}:  (wT)^n W_EE = {(w*T)**n * WEE:.8f}   W_EE = {WEE:.3e}   W_odd = {g:.8f}")
    check(f"(wT)^n W_EE at T=1e-6, n={n}", (w * 1e-6)**n * WEE, 1.0, 1e-5)
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
