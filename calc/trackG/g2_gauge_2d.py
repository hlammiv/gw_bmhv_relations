"""Track G, script 2: 2D Wilson-type operator in U(1) backgrounds, D(M) = sum_mu [sigma_mu (T_mu - T_mu^dag)/2 - r (T_mu + T_mu^dag)/2] + M.
Tree-level massless at M = 2r (1 species), M = 0 (central branch, 2 species), M = -2r (1 species).

Checks (asserted):
 (1) With an arbitrary (random, rough) U(1) field the central-branch operator obeys  eps D eps = -D, eps = (-1)^(x1+x2)
     (site parity survives gauging), g5-hermiticity, and hence det D >= 0; Wilson (M=2r) violates the first.
 (2) Spectral flow of H(M) = g5 D(M) in a background of topological charge Q (uniform flux + noise):
     eta(M) = (N_+ - N_-)/2 takes the values 0, s Q, -s Q, 0 on M > 2r, 0 < M < 2r, -2r < M < 0, M < -2r (s = +-1 fixed by conventions).
     The jump at M = 0 is 2Q and opposite to the jump at 2r: the two central-branch species have the same chirality with
     respect to g5 (flavour-singlet axial charge is anomalous with coefficient 2), while eps H(M) eps = -H(-M) forces eta(0) = 0.
 (3) The exact symmetry is not a chirality for the index: at M = 0, tr over near-zero modes of eps vanishes pairwise
     (spectrum of H(0) symmetric), i.e. no exact zero modes are forced at M=0; the 2Q crossings sit at +-M_i with M_i = O(a).
"""
import numpy as np

s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0]); sig = [s1, s2]
r = 1.0

def links(L, Q, noise, rng):
    U = np.ones((2, L, L), dtype=complex)
    x1, x2 = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
    U[1] = np.exp(2j * np.pi * Q * x1 / L**2)
    U[0] = np.where(x1 == L - 1, np.exp(-2j * np.pi * Q * x2 / L), 1.0)
    return U * np.exp(1j * noise * rng.normal(size=(2, L, L)))

def plaq_charge(U):
    P = U[0] * np.roll(U[1], -1, axis=0) * np.conj(np.roll(U[0], -1, axis=1)) * np.conj(U[1])
    return np.sum(np.angle(P)) / (2 * np.pi)

def dirac(U, M):
    L = U.shape[1]; V = L * L; idx = lambda a, b: (a % L) * L + (b % L)
    D = np.zeros((2 * V, 2 * V), dtype=complex)
    for a in range(L):
        for b in range(L):
            i = idx(a, b); D[2*i:2*i+2, 2*i:2*i+2] += M * np.eye(2)
            for mu, (da, db) in enumerate(((1, 0), (0, 1))):
                j = idx(a + da, b + db); u = U[mu, a, b]
                D[2*i:2*i+2, 2*j:2*j+2] += (sig[mu] - r * np.eye(2)) / 2 * u            # psibar(x) U psi(x+mu)
                D[2*j:2*j+2, 2*i:2*i+2] += (-sig[mu] - r * np.eye(2)) / 2 * np.conj(u)  # psibar(x+mu) U^dag psi(x)
    return D

rng = np.random.default_rng(3)
# ---- (1) exact symmetries with rough gauge field
L = 6; U = np.exp(2j * np.pi * rng.uniform(size=(2, L, L)))
eps = np.kron(np.diag([(-1.0) ** (a + b) for a in range(L) for b in range(L)]), np.eye(2)); G5 = np.kron(np.eye(L * L), s3)
D0, DW = dirac(U, 0.0), dirac(U, 2 * r)
assert np.allclose(eps @ D0 @ eps, -D0) and not np.allclose(eps @ DW @ eps, -DW)
assert np.allclose(G5 @ D0 @ G5, D0.conj().T)
ev = np.linalg.eigvalsh(G5 @ D0); assert np.allclose(np.sort(ev), np.sort(-ev))
det = np.linalg.det(D0); assert abs(det.imag) < 1e-8 * abs(det) and det.real > 0
print("(1) rough U(1) field: eps D eps = -D on the central branch (not for Wilson), g5-hermitian, spectrum of g5 D symmetric, det D > 0")

# ---- (2) spectral flow
def eta(U, M):
    ev = np.linalg.eigvalsh(np.kron(np.eye(U.shape[1] ** 2), s3) @ dirac(U, M))
    return (np.sum(ev > 0) - np.sum(ev < 0)) // 2, np.min(np.abs(ev))
for L, Q in ((8, 1), (8, 2), (10, -1)):
    U = links(L, Q, 0.05, rng); q = plaq_charge(U); assert abs(q - Q) < 1e-8
    vals = {M: eta(U, M)[0] for M in (3.0, 1.0, -1.0, -3.0)}
    s = vals[1.0] // Q if Q != 0 else 0
    print(f"(2) L={L} Q={Q}: eta(M=3,1,-1,-3) = {[int(vals[M]) for M in (3.0, 1.0, -1.0, -3.0)]},  eta(0) = {eta(U, 0.0)[0]}")
    assert abs(s) == 1 and vals[3.0] == 0 and vals[-3.0] == 0 and vals[1.0] == s * Q and vals[-1.0] == -s * Q
    assert eta(U, 0.0)[0] == 0
    # ---- (3) location of the crossings near M = 0
    Ms = np.linspace(-0.6, 0.6, 241); et = np.array([eta(U, M)[0] for M in Ms])
    cross = Ms[:-1][np.diff(et) != 0]; jumps = np.diff(et)[np.diff(et) != 0]
    print(f"    crossings near M=0 at {np.round(cross, 3)}, jumps {jumps}, min|eig H(0)| = {eta(U, 0.0)[1]:.3f}")
    assert abs(np.sum(jumps)) == 2 * abs(Q) and np.all(np.sign(jumps) == np.sign(jumps[0]))
    assert np.allclose(np.sort(cross + 0.0025), np.sort(-(cross + 0.0025)), atol=0.006)   # symmetric about M=0
print("ALL CHECKS PASSED")
