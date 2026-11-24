"""Referee J11, part 1: gamma matrices, Wick rotation, traces (independent of calc/trackJ11).

Two different Minkowski representations (Dirac and Weyl/chiral), metric (+,-,-,-).
Wick rotation x^0 = -i x_4 (t = -i tau).  gamma^mu d_mu = i gE_mu dE_mu fixes
gE_4 = s g^0, gE_k = -i s g^k (s = +-1).  We check gamma5_E = gE1 gE2 gE3 gE4 vs gamma5_M = i g0 g1 g2 g3.
Also: BM eq.(ABJ) in an explicit d = 6 BMHV realisation; 2D.
"""
import itertools
import numpy as np

I2 = np.eye(2); Z2 = np.zeros((2, 2))
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1]).astype(complex)
sig = [sx, sy, sz]
ok_all = True


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(("[PASS] " if cond else "[FAIL] ") + name)


def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def eps4(idx):
    if len(set(idx)) < 4:
        return 0
    return perm_sign(idx)


def reps():
    # Dirac rep
    g0 = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
    gk = [np.block([[Z2, s], [-s, Z2]]) for s in sig]
    yield "Dirac", [g0] + gk
    # Weyl rep (Peskin)
    g0 = np.block([[Z2, I2], [I2, Z2]]).astype(complex)
    gk = [np.block([[Z2, s], [-s, Z2]]) for s in sig]
    yield "Weyl", [g0] + gk


eta = np.diag([1., -1, -1, -1])
for name, g in reps():
    print("== rep", name)
    cl = all(np.allclose(g[m] @ g[n] + g[n] @ g[m], 2 * eta[m, n] * np.eye(4)) for m in range(4) for n in range(4))
    check(name + ": Clifford, mostly minus", cl)
    g5 = 1j * g[0] @ g[1] @ g[2] @ g[3]
    check(name + ": g5 = i g0g1g2g3 hermitian, g5^2 = 1", np.allclose(g5, g5.conj().T) and np.allclose(g5 @ g5, np.eye(4)))
    # trace with upper indices, eps^{0123} = +1
    c = np.trace(g5 @ g[0] @ g[1] @ g[2] @ g[3])
    print("   tr(g5 g^0 g^1 g^2 g^3) =", np.round(c, 12))
    good = all(np.isclose(np.trace(g5 @ g[a] @ g[b] @ g[cc] @ g[d]), -4j * eps4((a, b, cc, d)))
               for a, b, cc, d in itertools.product(range(4), repeat=4))
    check(name + ": tr(g5 g^a g^b g^c g^d) = -4i eps^{abcd} with eps^{0123}=+1 (all 256)", good)
    # BM / BS definition: g5 = -(i/4!) eps_{mnrs} g^m g^n g^r g^s, eps^{0123}=+1 -> eps_{0123} = -1
    G = np.zeros((4, 4), complex)
    for p in itertools.permutations(range(4)):
        G += (-perm_sign(p)) * g[p[0]] @ g[p[1]] @ g[p[2]] @ g[p[3]]  # eps_{p} = -sign(p)
    G *= -1j / 24
    check(name + ": BM/BS eq. -(i/4!) eps_{..} g g g g (eps_0123=-1) = i g0g1g2g3", np.allclose(G, g5))
    # helicity: positive-energy massless spinor along +z
    H = g[0] @ g[3]  # alpha_z = g0 g3, H = alpha_z p, p>0
    w, v = np.linalg.eigh(H)
    vp = v[:, w > 0]
    Sz = 0.5 * np.block([[sz, Z2], [Z2, sz]])
    # in the positive-energy subspace, g5 should act as 2 S_z
    M5 = vp.conj().T @ g5 @ vp; MS = vp.conj().T @ (2 * Sz) @ vp
    check(name + ": on E=+|p|, p||z: g5 = 2 S_z (g5=+1 right-handed)", np.allclose(M5, MS))
    # Wick rotations
    for direction in (+1, -1):        # x^0 = -i*direction*x4 ; direction=+1 physical
        for s in (+1, -1):
            # d_0 = i*direction d_4 ; need g^0 d_0 + g^k d_k = i gE_mu dE_mu
            # -> gE_4 = direction* g^0 * s ... solve: i gE_4 = i*direction g^0 -> gE_4 = direction g^0; gE_k = -i g^k
            gE4 = s * direction * g[0]
            gEk = [s * (-1j) * g[k] for k in (1, 2, 3)]
            gE = gEk + [gE4]
            # check: g^0 (i*direction) p4 + g^k p_k  == s * i gE_mu p_mu   (s just overall sign of map)
            herm = all(np.allclose(x, x.conj().T) for x in gE)
            cliff = all(np.allclose(gE[m] @ gE[n] + gE[n] @ gE[m], 2 * (m == n) * np.eye(4)) for m in range(4) for n in range(4))
            g5E = gE[0] @ gE[1] @ gE[2] @ gE[3]
            r = np.trace(g5E @ g5) / 4
            print(f"   rotation x0=-i*({direction})x4, overall sign s={s}: hermitian={herm}, Clifford={cliff}, g5E = {r.real:+.0f} g5M")
            if direction == 1:
                check(name + f": physical rotation, s={s}: g5E = -g5M", np.allclose(g5E, -g5))
            # Euclidean trace
            if direction == 1 and s == 1:
                e = all(np.isclose(np.trace(g5E @ gE[a] @ gE[b] @ gE[c2] @ gE[d]), 4 * eps4((a, b, c2, d)))
                        for a, b, c2, d in itertools.product(range(4), repeat=4))
                check(name + ": tr(g5E gE_a gE_b gE_c gE_d) = 4 eps_abcd, eps_1234=1", e)

# ---- 4-form under Wick map: eps^{mnrs} a_m b_n c_r d_s (Minkowski, lower comps) vs Euclidean
rng = np.random.default_rng(7)
vecE = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))   # Euclid components 1..4 (index 0..3 = 1,2,3,4)
# lower Minkowski: a_0 = i a_4 (since a_mu dx^mu: a_0 dx^0 = a_0(-i)dx4 = a_4 dx4 -> a_0 = i a_4), a_k = a_k
vecM = np.array([[1j * v[3], v[0], v[1], v[2]] for v in vecE])
def e4contract(v, epsfun):
    tot = 0
    for p in itertools.permutations(range(4)):
        tot += epsfun(p) * v[0][p[0]] * v[1][p[1]] * v[2][p[2]] * v[3][p[3]]
    return tot
for sM in (+1, -1):
    eM = e4contract(vecM, lambda p: sM * perm_sign(p))
    eE = e4contract(vecE, lambda p: perm_sign(p))
    print(f"   eps^0123={sM:+d}: eps^(M) abcd / eps_(E) abcd = {np.round(eM / eE, 12)}  (expected -i*eps^0123)")
    check(f"4-form ratio = -i eps^0123 (eps^0123={sM:+d})", np.isclose(eM / eE, -1j * sM))

# ---- eps F F vs E.B
E = rng.normal(size=3); B = rng.normal(size=3)
F = np.zeros((4, 4))
for i in range(3):
    F[0, i + 1] = E[i]; F[i + 1, 0] = -E[i]      # F_{0i} = E_i   (A^mu=(phi,A), F_{0i} = d_0 A_i - d_i A_0 = -dA^i/dt - grad phi = E)
lc3 = np.zeros((3, 3, 3))
for p in itertools.permutations(range(3)):
    lc3[p] = perm_sign(p)
for i in range(3):
    for j in range(3):
        F[i + 1, j + 1] = -sum(lc3[i, j, k] * B[k] for k in range(3))
epsFF = sum(perm_sign(p) * F[p[0], p[1]] * F[p[2], p[3]] for p in itertools.permutations(range(4)))
check("eps^{mnrs}F_mn F_rs = -8 E.B  (eps^0123=+1)", np.isclose(epsFF, -8 * E @ B))

# ---- 2D
g0 = sx.copy(); g1 = 1j * sy   # (g0)^2=1, (g1)^2=-1
check("2D Clifford", np.allclose(g1 @ g1, -I2) and np.allclose(g0 @ g1 + g1 @ g0, 0))
gE1 = -1j * g1; gE2 = g0          # x^0 = -i x_2: g^0 d_0 + g^1 d_1 = i(gE1 d1 + gE2 d2)
g5M = g0 @ g1; g5E = -1j * gE1 @ gE2
check("2D: g5M = g0 g1 equals g5E = -i gE1 gE2 (no flip)", np.allclose(g5M, g5E))
check("2D: Hamiltonian alpha = g0 g1 = g5M -> g5=+1 right movers", np.allclose(g0 @ g1, g5M))

# ---- BM eq.(ABJ) in explicit d=6 BMHV: 4D bar part x 2D hat part
# 6D mostly-minus gammas: Gamma^mu = g^mu (x) s3 for mu<4 ; Gamma^{4,5} = g5 (x) i s1, g5 (x) i s2 ; then
# BMHV gamma5 := g5_4D (x) 1 must commute with hats and anticommute with bars.
for name, g in reps():
    g5 = 1j * g[0] @ g[1] @ g[2] @ g[3]
    Gam = [np.kron(x, sz) for x in g] + [np.kron(np.eye(4), 1j * sx), np.kron(np.eye(4), 1j * sy)]
    eta6 = np.diag([1., -1, -1, -1, -1, -1])
    cl6 = all(np.allclose(Gam[m] @ Gam[n] + Gam[n] @ Gam[m], 2 * eta6[m, n] * np.eye(8)) for m in range(6) for n in range(6))
    G5 = np.kron(g5, sz)  # anticommutes with bar (g x sz)? check
    anti_bar = all(np.allclose(G5 @ Gam[m] + Gam[m] @ G5, 0) for m in range(4))
    comm_hat = all(np.allclose(G5 @ Gam[m] - Gam[m] @ G5, 0) for m in (4, 5))
    if not (anti_bar and comm_hat):
        # try g5 (x) 1
        G5 = np.kron(g5, np.eye(2))
        anti_bar = all(np.allclose(G5 @ Gam[m] + Gam[m] @ G5, 0) for m in range(4))
        comm_hat = all(np.allclose(G5 @ Gam[m] - Gam[m] @ G5, 0) for m in (4, 5))
    check(name + ": 6D Clifford, BMHV g5 anticommutes with bar, commutes with hat", cl6 and anti_bar and comm_hat)
    # BMHV gamma5 must equal the 4D product i G^0 G^1 G^2 G^3 restricted (BM def uses bar gammas)
    G5def = 1j * Gam[0] @ Gam[1] @ Gam[2] @ Gam[3]
    print("   i G0G1G2G3 = G5 ?", np.allclose(G5def, G5), " (BM's definition uses the 4D product)")
    G5 = G5def
    anti_bar = all(np.allclose(G5 @ Gam[m] + Gam[m] @ G5, 0) for m in range(4))
    comm_hat = all(np.allclose(G5 @ Gam[m] - Gam[m] @ G5, 0) for m in (4, 5))
    check(name + ": BM g5 = i G0G1G2G3 is BMHV", anti_bar and comm_hat)
    low = [eta6[m, m] * Gam[m] for m in range(6)]
    tot = sum((Gam[a] @ G5 + G5 @ Gam[a]) @ low[a] for a in range(6))
    T = np.trace(tot @ low[0] @ low[1] @ low[2] @ low[3])
    d = 6
    # eps_{0123} = -1 for eps^{0123}=+1
    print(f"   {name}: Tr({{G^a,g5}} G_a G_0 G_1 G_2 G_3) = {np.round(T, 10)} ; +8i(d-4)eps_0123 = {8j*(d-4)*(-1)} ; -8i(d-4)eps_0123 = {-8j*(d-4)*(-1)}")
    check(name + ": BM eq.(ABJ) true value (tr1=4) is -8i(d-4)eps_{mnrs} (printed +8i)", np.isclose(T / 2, -8j * (d - 4) * (-1)))
    # (Dirac trace normalisation: tr 1 = 8 here; BM's Tr 1 = 4 would halve it -> check normalisation-free ratio)
    T4 = np.trace(G5 @ Gam[0] @ Gam[1] @ Gam[2] @ Gam[3]) / 2   # normalised to tr 1 = 4
    print(f"   {name}: with tr1=4 normalisation: Tr(..) = {np.round(T/2,10)}, while tr(g5 g^0g^1g^2g^3) = {np.round(T4,10)}")

print("\nALL PASS" if ok_all else "\nSOME FAIL")
