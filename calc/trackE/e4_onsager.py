"""Track E, script 4: Hamiltonian side (1+1D).   (run with OMP_NUM_THREADS=1)

 (1) Exact many-body check (Jordan-Wigner, L=8, periodic) of the Chatterjee-Pace-Shao structure:
     H = -i sum (c+_j c_{j+1} + c_j c+_{j+1}),  Q_V,  Q_A = (i/2) sum a_j b_{j+1},  Qt_A = (Q_1+Q_{-1})/2,
     conservation, integrality of Q_A, [Q_V,Q_A] != 0, Onsager algebra, lattice Schwinger term.
 (2) The c-number of the Schwinger term is a vacuum expectation value: Tr h = 0 but <h> -> -2/pi, so
     <[q^V_j, qt^A_{j'+1/2}]> -> -(i/pi)(delta_{j,j'} - delta_{j-1,j'}).
 (3) Spectral flow of the gauge-invariant unquantized charge Qt_A(U): Delta Qt_A = -2 per flux quantum (anomaly 1/pi).
 (4) Single-particle GW-type relation (Yamaoka): (eps/2)^2 + q^2 = 1 for the Wilson form of the same Hamiltonian,
     and its continuum Kaluza-Klein/BMHV analogue h = k s3 + mu s1: qhat = s3 (1 - R_H h), R_H = mu s1/(k^2+mu^2),
     [qhat, h] = 0, qhat^2 = k^2/(k^2+mu^2).
 (5) Loop-algebra (Nambu) form of the Onsager algebra with a CONTINUOUS splitting parameter eps and momentum k:
     Q_eps <-> cos(k eps) t3 + sin(k eps) t2,  G_eps <-> -2 sin(k eps) t1   (continuum Majorana point splitting).
"""
import numpy as np
import sympy as sp

# ------------------------------------------------------------------ (1)
L = 8
sxm = np.array([[0, 1], [1, 0]], complex); szm = np.diag([1, -1]).astype(complex); I2 = np.eye(2, dtype=complex)
lower = np.array([[0, 1], [0, 0]], complex)      # annihilation on a single site
def site_op(op, j):
    mats = [szm] * j + [op] + [I2] * (L - j - 1)
    out = mats[0]
    for m_ in mats[1:]:
        out = np.kron(out, m_)
    return out
c = [site_op(lower, j) for j in range(L)]
cd = [x.conj().T for x in c]
dim = 2 ** L; one = np.eye(dim)
for i in range(L):
    for j in range(L):
        assert np.allclose(c[i] @ cd[j] + cd[j] @ c[i], (i == j) * one) and np.allclose(c[i] @ c[j] + c[j] @ c[i], 0)
a = [c[j] + cd[j] for j in range(L)]; b = [(c[j] - cd[j]) / 1j for j in range(L)]
comm = lambda x, y: x @ y - y @ x
P = lambda j: j % L                                   # periodic boundary condition (nu = 0)
H = sum(-1j * (cd[j] @ c[P(j + 1)] + c[j] @ cd[P(j + 1)]) for j in range(L))
assert np.allclose(H, H.conj().T)
Q = lambda n: sum(0.5j * a[j] @ b[P(j + n)] for j in range(L))
G = lambda n: sum(0.5j * (a[j] @ a[P(j + n)] - b[j] @ b[P(j + n)]) for j in range(L))
QV = Q(0); QA = Q(1); QtA = 0.5 * (Q(1) + Q(-1))
assert np.allclose(QV, sum(cd[j] @ c[j] - 0.5 * one for j in range(L)))
assert np.allclose(QtA, 0.5 * sum(cd[j] @ c[P(j + 1)] - c[j] @ cd[P(j + 1)] for j in range(L)))
for X in (QV, QA, QtA, Q(2), Q(-1), G(1), G(2)):
    assert np.allclose(comm(H, X), 0)
ev = np.linalg.eigvalsh(QA); assert np.allclose(ev, np.round(ev))
evt = np.linalg.eigvalsh(QtA); assert not np.allclose(evt, np.round(evt))
cVA = comm(QV, QA)
assert np.allclose(cVA, -sum(c[j] @ c[P(j + 1)] + cd[j] @ cd[P(j + 1)] for j in range(L)))
assert np.linalg.norm(cVA) > 1 and np.allclose(comm(QV, QtA), 0)
for n in range(-2, 3):
    for m in range(-2, 3):
        assert np.allclose(comm(Q(n), Q(m)), 1j * G(m - n))
        assert np.allclose(comm(G(n), G(m)), 0)
        assert np.allclose(comm(Q(n), G(m)), 2j * (Q(n - m) - Q(n + m)))
qV = lambda j: cd[P(j)] @ c[P(j)] - 0.5 * one
qtA = lambda j: 0.25j * (a[P(j)] @ b[P(j + 1)] - b[P(j)] @ a[P(j + 1)])
h = lambda j: -0.5j * (a[P(j)] @ a[P(j + 1)] + b[P(j)] @ b[P(j + 1)])
assert np.allclose(sum(h(j) for j in range(L)), H)
for j in range(L):
    for jp in range(L):
        assert np.allclose(comm(qV(j), qtA(jp)), 0.5j * ((j == jp) - (P(j - 1) == jp)) * h(jp))
assert abs(np.trace(h(0))) < 1e-12
# Schwinger term of the QUANTIZED densities q^A_{j+1/2} = (i/2) a_j b_{j+1}: operator valued, built from the two Majorana
# energy densities h^a = -(i/2) a_j a_{j+1}, h^b = -(i/2) b_j b_{j+1}  (h = h^a + h^b):
#   [q^V_j, q^A_{j'+1/2}] = i ( delta_{j,j'} h^b_{j'+1/2} - delta_{j-1,j'} h^a_{j'+1/2} )
# so that the sum over j, j' does not telescope:  [Q_V, Q_A] = i (H_b - H_a).
qA = lambda j: 0.5j * a[P(j)] @ b[P(j + 1)]
ha = lambda j: -0.5j * a[P(j)] @ a[P(j + 1)]
hb = lambda j: -0.5j * b[P(j)] @ b[P(j + 1)]
for j in range(L):
    for jp in range(L):
        assert np.allclose(comm(qV(j), qA(jp)), 1j * ((j == jp) * hb(jp) - (P(j - 1) == jp) * ha(jp)))
Ha = sum(ha(j) for j in range(L)); Hb = sum(hb(j) for j in range(L))
assert np.allclose(cVA, 1j * (Hb - Ha)) and np.allclose(comm(Ha, Hb), 0) and np.allclose(Ha + Hb, H)
print(f"(1) L={L}: [H,Q_n]=0, Q_A integer spectrum {sorted(set(np.round(ev).astype(int)))}, Qt_A not integer, "
      f"|[Q_V,Q_A]|_F = {np.linalg.norm(cVA):.2f}, Onsager relations and lattice Schwinger terms hold; [Q_V,Q_A] = i(H_b-H_a); Tr h = 0")

# ------------------------------------------------------------------ (2)
for Lb in (8, 64, 512, 4096):
    k = 2 * np.pi * (np.arange(Lb) + 0.5) / Lb - np.pi          # antiperiodic: unique ground state
    e = 2 * np.sin(k)
    print(f"(2) L={Lb:5d}: <h> = {e[e < 0].sum() / Lb:+.6f}   (-2/pi = {-2/np.pi:+.6f})")
assert abs(e[e < 0].sum() / Lb + 2 / np.pi) < 1e-5
# the operator in the Schwinger term is the nearest-neighbour hopping operator whatever H is (tight-binding f-sum rule):
k = 2 * np.pi * (np.arange(4096) + 0.5) / 4096 - np.pi
for gdef in (0.2, 0.5):
    eg = 2 * np.sin(k) + 2 * gdef * np.sin(3 * k); occ = eg < 0
    hnn = (2 * np.sin(k[occ])).sum() / 4096; edens = eg[occ].sum() / 4096
    assert abs(hnn + 2 / np.pi) < 1e-5 and abs(edens + 2 / np.pi) > 0.03
print("(2) with H -> H + g H_3 (g = 0.2, 0.5) the Fermi-sea value of the hopping operator stays -2/pi while the energy density changes")

# ------------------------------------------------------------------ (3)
for Lb in (16, 64, 256, 1024):
    k = 2 * np.pi * (np.arange(Lb) + 0.5) / Lb - np.pi
    occ = np.sin(k) < 0
    dA = 2 * np.pi / Lb
    dQ = np.cos(k[occ] - dA).sum() - np.cos(k[occ]).sum()
    print(f"(3) L={Lb:5d}: Delta Qt_A over one flux quantum = {dQ:+.6f}   (anomaly: -2)")
assert abs(dQ + 2) < 1e-4

# ------------------------------------------------------------------ (4)
# Yamaoka App. B, built from the paper's definitions: psi_j = (c_{2j}, i c_{2j+1}), g0 = s1, g1 = -s3, g5 = s2,
# D_W(m) = (1/2){ g1 (nabla + nabla^+) - nabla^+ nabla } - m,   Q_chi = sum psi^+ g5 (1 - D_W(0)/2) psi.
Nc = 6; n2 = 2 * Nc
s1n = np.array([[0, 1], [1, 0]], complex); s2n = np.array([[0, -1j], [1j, 0]]); s3n = np.diag([1.0 + 0j, -1.0])
Sh = np.roll(np.eye(Nc), 1, axis=1)                                   # (Sh psi)_j = psi_{j+1}
nab = Sh - np.eye(Nc); nabd = np.eye(Nc) - Sh.T; lap = Sh + Sh.T - 2 * np.eye(Nc)
DW = lambda m_: 0.5 * (np.kron(nab + nabd, -s3n) - np.kron(lap, np.eye(2))) - m_ * np.eye(n2)
D0 = DW(0.0); D1 = DW(1.0); G5 = np.kron(np.eye(Nc), s2n); G0 = np.kron(np.eye(Nc), s1n)
assert np.allclose(D1.conj().T @ D1, np.eye(n2))                      # D_W(1) unitary  => D_W(0) = 1 + D_W(1) is of overlap form
assert np.allclose(G5 @ D0 + D0 @ G5, D0 @ G5 @ D0)                   # Hamiltonian GW relation
Umap = np.zeros((n2, n2), complex)
for j in range(Nc):
    Umap[2 * j, 2 * j] = 1; Umap[2 * j + 1, 2 * j + 1] = 1j           # psi = Umap c
hW = Umap.conj().T @ G0 @ D0 @ Umap
qchi = Umap.conj().T @ G5 @ (np.eye(n2) - D0 / 2) @ Umap
hop = np.roll(np.eye(n2), 1, axis=1)                                  # c_j^+ c_{j+1}
assert np.allclose(hW, 1j * (hop - hop.T))                            # Yamaoka's H = -(CPS's H): opposite overall sign
assert np.allclose(qchi, 0.5 * (hop + hop.T))                         # Q_chi = (1/2) sum (c_j^+ c_{j+1} + h.c.) = Qt_A  exactly
assert np.allclose(hW @ qchi, qchi @ hW) and np.allclose(hW @ hW / 4 + qchi @ qchi, np.eye(n2))
k_, mu_ = sp.symbols('k mu', real=True, positive=True)
s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
hk = k_ * s3 + mu_ * s1; E2 = k_**2 + mu_**2
RH = mu_ * s1 / E2
qhat = s3 * (sp.eye(2) - RH * hk)
assert sp.simplify(qhat - k_ * hk / E2) == sp.zeros(2, 2)
assert sp.simplify(qhat * hk - hk * qhat) == sp.zeros(2, 2)
assert sp.simplify(qhat * qhat - (k_**2 / E2) * sp.eye(2)) == sp.zeros(2, 2)
print("(4) Yamaoka: Q_chi = psi^+ g5 (1 - D_W/2) psi = Qt_A built from D_W (GW relation, sign of H noted), (eps/2)^2 + q^2 = 1; continuum KK analogue: qhat = s3(1 - R_H h) = k h/E^2, R_H = mu s1/E^2, qhat^2 = k^2/E^2")

# ------------------------------------------------------------------ (5)
e1, e2, kk = sp.symbols('epsilon1 epsilon2 k', real=True)
Mq = lambda e: sp.cos(kk * e) * s3 + sp.sin(kk * e) * s2
Mg = lambda e: -2 * sp.sin(kk * e) * s1
cm = lambda x, y: x * y - y * x
Z = sp.zeros(2, 2)
assert sp.simplify(cm(Mq(e1), Mq(e2)) - sp.I * Mg(e2 - e1)) == Z
assert sp.simplify(cm(Mg(e1), Mg(e2))) == Z
assert sp.simplify(cm(Mq(e1), Mg(e2)) - 2 * sp.I * (Mq(e1 - e2) - Mq(e1 + e2))) == Z
# particle-hole (Nambu) consistency  M(k) = - t1 M(-k)^T t1, needed for (1/2) Psi+ M Psi to be a non-redundant bilinear
for Mfun in (Mq, Mg):
    Mk = Mfun(e1); assert sp.simplify(Mk + s1 * Mk.subs(kk, -kk).T * s1) == Z
# lattice cross-check of the dictionary Q_n <-> cos(kn) t3 + sin(kn) t2 against the many-body operators of part (1)
ks = 2 * np.pi * np.arange(L) / L
gam = [sum(np.exp(-1j * kv * j) * c[j] for j in range(L)) / np.sqrt(L) for kv in ks]
def bilinear(Mfun_num):
    out = np.zeros((dim, dim), complex)
    for i, kv in enumerate(ks):
        im = (-i) % L
        Psi = [gam[i], gam[im].conj().T]; Psid = [gam[i].conj().T, gam[im]]
        Mnum = Mfun_num(kv)
        for r in range(2):
            for s in range(2):
                out += 0.5 * Mnum[r, s] * Psid[r] @ Psi[s]
    return out
t1 = np.array([[0, 1], [1, 0]], complex); t2 = np.array([[0, -1j], [1j, 0]]); t3 = np.diag([1.0 + 0j, -1.0])
for n in (0, 1, 2, -1):
    assert np.allclose(bilinear(lambda kv: np.cos(kv * n) * t3 + np.sin(kv * n) * t2), Q(n))
    if n:
        assert np.allclose(bilinear(lambda kv: -2 * np.sin(kv * n) * t1), G(n))
print("(5) Nambu loop-algebra form verified: lattice Q_n, G_n reproduced; continuous-(eps,k) Onsager relations hold symbolically")
print("e4: all assertions passed")
