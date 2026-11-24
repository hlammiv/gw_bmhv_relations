"""Track G, script 4: Wilson term to a free (sterile) partner -- the literal lattice transcription of the BMHV
chiral structure (the chirality-commuting term pairs the interacting chirality with a non-interacting one).

2D, chiral basis g5 = sigma_3:   M[U] = [[ W , C[U] ],[ C' , W ]],   C = d_1 - i d_2 (gauged),  C' = d_1 + i d_2 (free),
W = free Wilson term (not gauged, hence not gauge invariant).  The action is invariant under a constant shift of the
sterile component because W and C' annihilate constants.

Checks (asserted):
 (A) exact non-renormalization.  For ANY ensemble of gauge fields, Gamma = <M[U]^{-1}>^{-1} has its chirality-flip blocks
     equal to the tree-level W and its sterile kinetic block equal to the free C', to machine precision; only the block C is
     renormalized.  Contrast: the ordinary (fully gauged) Wilson operator, whose chirality-flip block is renormalized
     (the additive mass).  Same ensemble, same code path.
 (B) the price.  Vacuum polarization at zero momentum from a constant background, K_mu = d^2/dA_mu^2 int_p ln det M(p;A):
     zero for the gauge-invariant Wilson operator, non-zero for the sterile-partner operators in 2D and in 4D
     (4D: coefficient of the e^2/a^2 photon-mass counterterm).  Chiral (one gauged Weyl) and vector-like
     (both chiralities gauged, two sterile partners) versions.
"""
import numpy as np

s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1.0])
sig = [s1, s2]

def dirac(U, r, M):
    L = U.shape[1]; V = L * L; idx = lambda a, b: (a % L) * L + (b % L)
    D = np.zeros((2 * V, 2 * V), dtype=complex)
    for a in range(L):
        for b in range(L):
            i = idx(a, b); D[2*i:2*i+2, 2*i:2*i+2] += M * s0
            for mu, (da, db) in enumerate(((1, 0), (0, 1))):
                j = idx(a + da, b + db); u = U[mu, a, b]
                D[2*i:2*i+2, 2*j:2*j+2] += (sig[mu] - r * s0) / 2 * u
                D[2*j:2*j+2, 2*i:2*i+2] += (-sig[mu] - r * s0) / 2 * np.conj(u)
    return D

# ---------------- (A) ----------------
rng = np.random.default_rng(5); L = 6; V = L * L; r = 1.0; mass = 0.3      # mass: only to keep every matrix comfortably invertible
one = np.ones((2, L, L), dtype=complex)
up = np.kron(np.ones((V, V)), np.array([[0, 1], [0, 0]]))                        # mask of the C block (row spin 0, column spin 1)
Dfree = dirac(one, r, 2 * r + mass)
blk = lambda A, a, b: A[a::2, b::2]
Ssum_st = 0; Ssum_w = 0; K = 40
for _ in range(K):
    U = np.exp(1j * 0.7 * rng.normal(size=(2, L, L)))
    kin = dirac(U, 0.0, 0.0) - dirac(one, 0.0, 0.0)
    Mst = Dfree + up * kin                                                 # only C is gauged
    Ssum_st = Ssum_st + np.linalg.inv(Mst); Ssum_w = Ssum_w + np.linalg.inv(dirac(U, r, 2 * r + mass))
G_st = np.linalg.inv(Ssum_st / K); G_w = np.linalg.inv(Ssum_w / K)
d = {name: [np.max(np.abs(blk(G, a, b) - blk(Dfree, a, b))) for (a, b) in ((0, 0), (1, 1), (1, 0), (0, 1))] for name, G in (("sterile", G_st), ("wilson", G_w))}
print("(A) max |Gamma - tree| in blocks [W(00), W(11), C'(10), C(01)]")
for k, v in d.items(): print(f"    {k:8s}", ["%.2e" % x for x in v])
assert max(d["sterile"][:3]) < 1e-10 and d["sterile"][3] > 1e-2
assert min(d["wilson"][:2]) > 1e-2
# zero-momentum projection of the chirality-flip block = mass
zm = lambda G: np.sum(blk(G, 0, 0)).real / V
print(f"    zero-momentum mass term: tree {zm(Dfree):.6f}, sterile {zm(G_st):.6f}, gauged Wilson {zm(G_w):.6f}")
assert abs(zm(G_st) - zm(Dfree)) < 1e-10 and abs(zm(G_w) - zm(Dfree)) > 1e-2

# ---------------- (B) ----------------
def K2(detfun, d, N, mu=0, h=1e-3):
    n = (np.arange(N) + 0.5) * 2 * np.pi / N
    P = np.stack(np.meshgrid(*([n] * d), indexing='ij'), axis=-1)
    def f(A):
        a = np.zeros(d); a[mu] = A
        return np.mean(np.log(np.abs(detfun(P, a))))
    return (f(h) + f(-h) - 2 * f(0)) / h**2

MIR = [0.2]
W = lambda p: MIR[0] + np.sum(1 - np.cos(p), axis=-1)   # MIR: infrared regulator mass (finite-volume flux dependence ~ exp(-MIR N))
def det2_wilson(p, a):      # fully gauged: everything shifted
    q = p + a; return np.sum(np.sin(q)**2, axis=-1) + W(q)**2
def det2_chiral(p, a):      # W^2 - C(p+a) C'(p),  C = i s1 + s2, C' = i s1 - s2
    q = p + a
    return W(p)**2 - (1j * np.sin(q[..., 0]) + np.sin(q[..., 1])) * (1j * np.sin(p[..., 0]) - np.sin(p[..., 1]))
def det_blocks(p, a, gam, chiral):
    """det of [[i g.s(p+a), W(p)],[W(p), i g.s(p)]] (vector-like, two Dirac fields psi, chi)  or, if chiral,
       of the single Dirac operator with only the P_L-projected kinetic term shifted."""
    n = gam[0].shape[0]; q = p + a
    sl = lambda k: sum(1j * np.sin(k[..., m])[..., None, None] * gam[m] for m in range(len(gam)))
    Wm = W(p)[..., None, None] * np.eye(n)
    if chiral:
        g5 = np.diag([1.0] * (n // 2) + [-1.0] * (n // 2)); PL = (np.eye(n) - g5) / 2; PR = (np.eye(n) + g5) / 2
        return np.linalg.det(sl(q) @ PL + sl(p) @ PR + Wm)
    top = np.concatenate([sl(q), Wm], axis=-1); bot = np.concatenate([Wm, sl(p)], axis=-1)
    return np.linalg.det(np.concatenate([top, bot], axis=-2))
g4d = [np.kron(s2, s) for s in (s1, s2, s3)] + [np.kron(s1, s0)]      # chiral basis, g5 = diag(1,1,-1,-1) up to sign
g5 = g4d[0] @ g4d[1] @ g4d[2] @ g4d[3]; assert np.allclose(np.abs(np.diag(g5)), 1) and np.allclose(g5, np.diag(np.diag(g5)))
print("(B) K = d^2/dA^2 int_p ln|det M(p;A)|  (photon mass^2 = -e^2 K in lattice units; 4D: coefficient of 1/a^2)")
for mir in (0.2, 0.1):
    MIR[0] = mir; res = {}
    res["2D Wilson (gauge invariant)"] = [K2(det2_wilson, 2, N) for N in (128, 256)]
    res["2D chiral, sterile partner"] = [K2(det2_chiral, 2, N) for N in (128, 256)]
    res["2D vector, sterile partners"] = [K2(lambda p, a: det_blocks(p, a, sig, False), 2, N) for N in (128, 256)]
    res["4D Wilson (gauge invariant)"] = [K2(lambda p, a: det_blocks(p + a, 0 * a, g4d, True), 4, N) for N in (16, 24)]
    res["4D chiral, sterile partner"] = [K2(lambda p, a: det_blocks(p, a, g4d, True), 4, N) for N in (16, 24)]
    res["4D vector, sterile partners"] = [K2(lambda p, a: det_blocks(p, a, g4d, False), 4, N) for N in (16, 24)]
    print(f"  infrared mass {mir}")
    for k, v in res.items(): print(f"    {k:30s} {v[0]:+.6f}  {v[1]:+.6f}")
    for k, v in res.items():
        if "sterile" in k: assert abs(v[1]) > 1e-2 and abs(v[0] - v[1]) < 0.02 * abs(v[1]), k
        else: assert abs(v[1]) < 2e-4, k
# consistency: the 2D chiral 2x2 formula against the generic block code
chk = K2(lambda p, a: det_blocks(p, a, sig, True), 2, 256)
print(f"    cross-check 2D chiral via generic code: {chk:+.6f}"); assert abs(chk - res['2D chiral, sterile partner'][1]) < 1e-6
print("ALL CHECKS PASSED")
