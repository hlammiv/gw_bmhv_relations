"""Referee G, script 2: additive mass shift measured on explicit gauge fields (no perturbative vertices, no
symmetric integration grid).  4D, L^4 periodic lattice, quenched non-compact U(1):
   A_mu(x) Gaussian with <A_mu(k) A_nu(-k)> = g^2 delta_{mu nu} / khat^2 (zero mode dropped), U = exp(i A).
For each configuration build the full matrix D_M[U] and solve for the propagator; average over configurations
(each of which breaks every lattice symmetry), then
   Gamma(p) = < S(p,p) >^{-1},   m(p) = tr Gamma(p) / 4 .
Measured:
  central branch family D_M = sum_mu [gamma_mu (T-T^+)/2 - (T+T^+)/2] + M at the species corner p* = (pi,pi,0,0)
  and at its site-parity partner p*+Pi = (0,0,pi,pi):
      add(M) = [ m(p*; M) - m(p*+Pi; M) ] / 2  - 0    (tree level: W(p*) = W(p*+Pi) = 0, so m = M at both)
  Per configuration eps D_M eps = -D_{-M} only relates M to -M (checked in a first run: the M=-0.4 line was the exact mirror of M=+0.4).  At fixed M != 0 nothing relates the two corners
  configuration by configuration; equality of the two is the hypercubic part of the author's Prop. 4, true only on
  average.  So  d(M) = m(p*;M) - m(p*+Pi;M)  -> 0  is a test (to all orders in g, quenched) that is not built in.
  Controls with the same fields: the anisotropic operator W = -(c1+c2+c3+3c4) + M at its corners (0,0,0,pi) and
  (pi,pi,pi,0) (not related by a lattice rotation): d != 0, i.e. the corner mass splitting ~ 2*0.11 g^2 claimed by the
  author; and ordinary Wilson, shift of m(0) from tree level.
Each number is compared with the one-loop finite-volume sum on the same L^4 momentum set (zero mode dropped),
computed with the vertices of r1.
"""
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from r1_selfenergy_asym import gam, one, op_wilson, integrand, Dp

L = 4; V = L ** 4
g2 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4
ncfg = int(sys.argv[2]) if len(sys.argv) > 2 else 400
M0 = 0.4
rng = np.random.default_rng(20261117)
coords = np.stack(np.meshgrid(*([np.arange(L)] * 4), indexing='ij'), axis=-1).reshape(V, 4)
idx = lambda c: ((c[:, 0] % L) * L + (c[:, 1] % L)) * L * L + (c[:, 2] % L) * L + (c[:, 3] % L)
kk = 2 * np.pi * coords / L
kh2 = np.sum(4 * np.sin(kk / 2) ** 2, axis=1)


def gauge_field():
    """real A_mu(x), <A(k)A(-k)> = g2/khat^2; lives at the link midpoint (phase irrelevant for the distribution)."""
    A = np.zeros((4, V))
    for mu in range(4):
        eta = np.fft.fftn(rng.normal(size=(L, L, L, L))).reshape(V)          # <|eta_k|^2> = V
        amp = np.where(kh2 > 0, np.sqrt(g2 / np.maximum(kh2, 1e-30)), 0.0)
        A[mu] = np.real(np.fft.ifftn((eta * amp).reshape(L, L, L, L))).reshape(V)
    return A


def build(A, cs, M):
    """D = sum_mu [ gamma_mu (T_mu - T_mu^+)/2 - cs_mu (T_mu + T_mu^+)/2 ] + M,  (T_mu psi)(x) = U_mu(x) psi(x+mu)."""
    rows = np.arange(V); D = sp.identity(4 * V, dtype=complex, format='csr') * M
    for mu in range(4):
        e = np.zeros(4, int); e[mu] = 1
        fwd = idx(coords + e); u = np.exp(1j * A[mu])
        Tm = sp.csr_matrix((u, (rows, fwd)), shape=(V, V))
        Td = Tm.conj().T
        D = D + sp.kron(Tm - Td, gam[mu] / 2) - cs[mu] * sp.kron(Tm + Td, one / 2)
    return D.tocsc()


def planewave(p):
    ph = np.exp(1j * coords @ np.asarray(p)) / np.sqrt(V)
    return np.kron(ph[:, None], np.eye(4))                                    # (4V, 4)


def measure(cs, M, plist, fields):
    """returns array (ncfg, len(plist), 4, 4) of S(p,p) per configuration"""
    out = np.zeros((len(fields), len(plist), 4, 4), complex)
    B = [planewave(p) for p in plist]
    for c, A in enumerate(fields):
        X = np.linalg.solve(build(A, cs, M).toarray(), np.concatenate(B, axis=1))
        for j, b in enumerate(B):
            out[c, j] = b.conj().T @ X[:, 4 * j:4 * j + 4]
    return out


def scal(Sbar):
    return (np.trace(np.linalg.inv(Sbar)) / 4).real


def jack(Sall, f, nb=20):
    n = Sall.shape[0]; full = f(Sall.mean(axis=0)); blocks = np.array_split(np.arange(n), nb)
    vals = np.array([f(np.delete(Sall, b, axis=0).mean(axis=0)) for b in blocks])
    return full, np.sqrt((nb - 1) * np.mean((vals - vals.mean()) ** 2))


def oneloop_fv(cs, M, p):
    """finite-volume one-loop scalar part on the L^4 momentum set, zero mode dropped (vertices of r1)."""
    op = op_wilson(M, cs=cs)
    k = kk[kh2 > 0]
    return (np.trace(np.sum(integrand(op, p, k), axis=0)) / 4).real / V


pi = np.pi
fields = [gauge_field() for _ in range(ncfg)]
# sanity: plaquette-free check of the photon propagator normalisation
a2 = np.mean([np.mean(A ** 2) for A in fields]); print(f"g^2 = {g2}, {ncfg} configurations, <A^2> = {a2:.5f} (expect {g2*np.sum(1/kh2[kh2>0])/V:.5f})")
tests = [
    ("central branch", (1, 1, 1, 1), M0, [pi, pi, 0, 0], [0, 0, pi, pi]),
    ("central branch", (1, 1, 1, 1), M0, [pi, 0, pi, 0], [0, pi, 0, pi]),
    ("central branch", (1, 1, 1, 1), 0.1, [pi, pi, 0, 0], [0, 0, pi, pi]),
    ("anisotropic (1,1,1,3)", (1, 1, 1, 3), M0, [0, 0, 0, pi], [pi, pi, pi, 0]),
]
for name, cs, M, pa, pb in tests:
    S = measure(cs, M, [pa, pb], fields)
    ma = jack(S, lambda s: scal(s[0])); mb = jack(S, lambda s: scal(s[1])); d = jack(S, lambda s: scal(s[0]) - scal(s[1]))
    Wa = M - sum(c * np.cos(q) for c, q in zip(cs, pa)); Wb = M - sum(c * np.cos(q) for c, q in zip(cs, pb))
    la = oneloop_fv(cs, M, pa); lb = oneloop_fv(cs, M, pb)
    print(f"{name:22s} M={M:+.1f}: m(pa)-W = {ma[0]-Wa:+.5f}({ma[1]:.5f}) [1-loop FV {g2*la:+.5f}]   m(pb)-W = {mb[0]-Wb:+.5f}({mb[1]:.5f}) [1-loop FV {g2*lb:+.5f}]")
    print(f"{'':22s}         corner splitting d = m(pa)-m(pb) = {d[0]:+.5f} +- {d[1]:.5f}   [1-loop FV {g2*(la-lb):+.5f}]", flush=True)
S = measure((1, 1, 1, 1), 4.0 + M0, [[0, 0, 0, 0]], fields)
m = jack(S, lambda s: scal(s[0])); l = oneloop_fv((1, 1, 1, 1), 4.0 + M0, [0, 0, 0, 0])
print(f"{'Wilson':22s} M=4{M0:+.1f}: m(0) - tree = {m[0]-M0:+.5f}({m[1]:.5f}) [1-loop FV {g2*l:+.5f}; infinite-volume massless value {g2*0.325714:+.5f}]")
