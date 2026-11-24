"""Track G, script 3: one-loop fermion self-energy at a species point, U(1) gauge field, 4D, Feynman gauge.

Operator class (lattice units a=1):  D(p) = C0 + sum_mu sum_n C[mu][n] exp(i n p_mu),  C 4x4 matrices,
gauge-covariantized with straight n-link paths, U_mu(x) = exp(i g A_mu(x+mu/2)).
Vertices (derived in trackG.tex, tested here against an explicit D[U] in part 0):
  one photon (fermion p -> p', photon k = p'-p, direction mu):
        V_mu(p',p) = sum_n i C[mu][n] exp(i n (p+p')_mu/2) sin(n k_mu/2)/sin(k_mu/2)
  two photons contracted (tadpole):   -(1/2) sum_n C[mu][n] exp(i n p_mu) sin^2(n k_mu/2)/sin^2(k_mu/2)
  Sigma(p)/g^2 = sum_mu int_k G(k) { tadpole_mu(p;k) - V_mu(p,p+k) S(p+k) V_mu(p+k,p) },  G = 1/khat^2,
  D_eff = D + Sigma.
Integration: k_mu = x_mu - sin(2 x_mu)/2 on a half-offset periodic grid (Jacobian vanishes at every BZ corner,
where the photon and all species poles sit); the grid is invariant under permutations, reflections and
shifts by pi, so symmetry zeros are exact while generic values converge as N grows.

Literature constants (revision): the values printed below as "from memory" were located by the referee by web
search (not read): Wilson 51.434712 in hep-lat/0211036; Karsten-Wilczek d_3 = -29.53230 in arXiv:1006.2009.
Independent recomputation on asymmetric grids: calc/refG/r1_selfenergy_asym.py.

Claims tested (asserts):
 (0) vertex formulas vs numerical expansion of an explicit gauged 1D hopping matrix (n = 1, 2, -2, 3);
     lattice Ward identity  sum_mu 2 sin(k_mu/2) V_mu(p+k,p) = D(p+k) - D(p).
 (a) Wilson r=1: Sigma(0) = s*1 with s -> 51.4347/(16 pi^2) = 0.325714 (literature value quoted FROM MEMORY;
     tadpole part 2 r Z0, Z0 = 0.154933...).  This validates the engine and exhibits the 1/a mass.
 (b) central branch (M=0) at p* = (pi,pi,0,0): the full 4x4 Sigma(p*) vanishes after integration,
     although the integrand does not vanish pointwise.  Off the central branch (M=0.5) it does not vanish.
 (c) 'more evanescent' Wilson term r sum (1-cos p)^2 = O(p^4): Sigma(0) scalar part is NOT zero.
 (d) Wilson term only in two 'extra' directions (exactly zero on the p3=p4=0 sector): Sigma(0) != 0.
 (e) anisotropic one-link two-species operator W = -r(c1+c2+c3+3 c4): scalar part at p*=(0,0,0,pi) != 0.
 (f) Karsten-Wilczek: exact {g5,D}=0, but Sigma(0) = i g4 c3 with c3 != 0 (dimension-3 counterterm).
 (g) naive: Sigma(0) = 0 pointwise.
 (h) central branch away from the species point, Sigma(p*+q e_mu), q = 0.3 (smallest N only): the kinetic coefficients
     obey a_1 = -a_3 (the tree-level sign pattern, so the dimension-4 kinetic term stays Lorentz invariant after the
     species field redefinition), while the scalar part is non-zero and odd under 1 <-> 3: the O(a) term
     ~ (q_1^2+q_2^2-q_3^2-q_4^2) that breaks Lorentz invariance inside one species.
"""
import sys
import numpy as np

# ---------- gamma matrices (hermitian, chiral basis) ----------
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]]); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1])
g = [np.kron(s2, s) for s in (s1, s2, s3)] + [np.kron(s1, s0)]
g5 = g[0] @ g[1] @ g[2] @ g[3]
one = np.eye(4, dtype=complex)
for m in range(4):
    for n in range(4):
        assert np.allclose(g[m] @ g[n] + g[n] @ g[m], 2 * (m == n) * one)
assert np.allclose(g5 @ g5, one)


class Op:
    def __init__(self, C0, C, name):
        self.C0, self.C, self.name = np.asarray(C0, dtype=complex), C, name

    def D(self, p):                      # p: (..., 4)  ->  (..., 4, 4)
        out = np.zeros(p.shape[:-1] + (4, 4), dtype=complex) + self.C0
        for mu in range(4):
            for n, c in self.C[mu].items():
                out = out + np.exp(1j * n * p[..., mu])[..., None, None] * c
        return out

    def V(self, mu, pout, pin):
        k = (pout - pin)[..., mu]; mid = 0.5 * (pout + pin)[..., mu]
        out = 0
        for n, c in self.C[mu].items():
            out = out + (1j * np.exp(1j * n * mid) * np.sin(n * k / 2) / np.sin(k / 2))[..., None, None] * c
        return out

    def tad(self, mu, p, k):
        out = 0
        for n, c in self.C[mu].items():
            out = out + (-0.5 * np.exp(1j * n * p[mu]) * np.sin(n * k[..., mu] / 2) ** 2 / np.sin(k[..., mu] / 2) ** 2)[..., None, None] * c
        return out


def hop(vec, sca):
    """nearest-neighbour: D = sum_mu [ i vec_mu sin p_mu + sca_mu cos p_mu ] (matrix coefficients)."""
    return [{1: vec[mu] / 2 + sca[mu] / 2, -1: -vec[mu] / 2 + sca[mu] / 2} for mu in range(4)]


def wilson(r=1.0, M=None, cs=(1, 1, 1, 1), name="Wilson"):
    M = r * sum(cs) if M is None else M
    return Op(M * one, hop(g, [-r * c * one for c in cs]), name)


def wilson2(r=1.0):
    # W = r sum_mu (1 - cos p)^2 = r sum_mu (3/2 - 2 cos p + cos(2p)/2)
    C = hop(g, [-2 * r * one] * 4)
    for mu in range(4):
        C[mu][2] = r / 4 * one; C[mu][-2] = r / 4 * one
    return Op(4 * 1.5 * r * one, C, "Wilson^2 (1-cos)^2")


def karsten_wilczek(r=1.0):
    sca = [-1j * r * g[3]] * 3 + [0 * one]
    return Op(3j * r * g[3], hop(g, sca), "Karsten-Wilczek")


def sigma(op, p, N, parts=False):
    """returns Sigma(p)/g^2 (4x4), and max |scalar part of the integrand| if parts."""
    x = (np.arange(N) + 0.5) * 2 * np.pi / N
    kk = x - 0.5 * np.sin(2 * x); jj = 1 - np.cos(2 * x)
    p = np.asarray(p, dtype=float)
    tot = np.zeros((4, 4), dtype=complex); tadp = np.zeros((4, 4), dtype=complex); mx = 0.0
    K2, K3, K4 = np.meshgrid(kk, kk, kk, indexing='ij'); J3 = jj[:, None, None] * jj[None, :, None] * jj[None, None, :]
    for i in range(N):
        k = np.stack([np.full_like(K2, kk[i]), K2, K3, K4], axis=-1)
        w = jj[i] * J3 / N ** 4
        G = 1.0 / np.sum(4 * np.sin(k / 2) ** 2, axis=-1)
        S = np.linalg.inv(op.D(p + k))
        integ = np.zeros(k.shape[:-1] + (4, 4), dtype=complex); tt = 0
        for mu in range(4):
            t = op.tad(mu, p, k)
            tt = tt + t
            integ += t - op.V(mu, p + 0 * k, p + k) @ S @ op.V(mu, p + k, p + 0 * k)
        integ *= G[..., None, None]
        tot += np.einsum('abc,abcij->ij', w, integ)
        tadp += np.einsum('abc,abcij->ij', w, tt * G[..., None, None])
        mx = max(mx, np.max(np.abs(np.einsum('abcii->abc', integ))) / 4)
    return (tot, tadp, mx) if parts else tot


def check_vertices():
    """explicit gauged hopping matrix on a 1D ring, expanded to second order in g, vs the formulas."""
    rng = np.random.default_rng(1); L = 12
    A = rng.normal(size=L)                                  # A[x] lives on link (x, x+1)
    def Dg(gc, n):
        M = np.zeros((L, L), dtype=complex)
        for xs in range(L):
            if n > 0:
                ph = sum(A[(xs + j) % L] for j in range(n))
            else:
                ph = -sum(A[(xs - j - 1) % L] for j in range(-n))
            M[xs, (xs + n) % L] = np.exp(1j * gc * ph)
        return M
    mom = 2 * np.pi * np.arange(L) / L
    F = np.exp(1j * np.outer(np.arange(L), mom)) / np.sqrt(L)       # columns = plane waves
    Akf = lambda q: np.sum(A * np.exp(-1j * q * (np.arange(L) + 0.5))) / L                 # A(x+1/2)=sum_k Ak e^{ik(x+1/2)}
    Ak = np.array([Akf(q) for q in mom])
    worst = 0
    for n in (1, 2, -2, 3):
        h = 1e-3
        D1 = (Dg(h, n) - Dg(-h, n)) / (2 * h); D2 = (Dg(h, n) + Dg(-h, n) - 2 * Dg(0, n)) / h ** 2
        D1k = F.conj().T @ D1 @ F; D2k = F.conj().T @ D2 @ F
        for a in range(L):
            for b in range(L):
                if a == b: continue
                k = mom[a] - mom[b]
                form = 1j * np.exp(1j * n * (mom[a] + mom[b]) / 2) * np.sin(n * k / 2) / np.sin(k / 2) * Akf(k)
                worst = max(worst, abs(D1k[a, b] - form))
        # diagonal of second-order term: (1/2) D2 = -(1/2) e^{inp} sum_k |A_k|^2 (sin(nk/2)/sin(k/2))^2  (+ k=0 term n^2)
        for b in range(L):
            ssum = sum(abs(Ak[q]) ** 2 * (n ** 2 if q == 0 else (np.sin(n * mom[q] / 2) / np.sin(mom[q] / 2)) ** 2) for q in range(L))
            worst = max(worst, abs(0.5 * D2k[b, b] + 0.5 * np.exp(1j * n * mom[b]) * ssum))
    return worst


def ward(op):
    rng = np.random.default_rng(2); p = rng.uniform(-3, 3, 4); k = rng.uniform(-3, 3, 4)
    lhs = sum(2 * np.sin(k[mu] / 2) * op.V(mu, p + k, p) for mu in range(4))
    return np.max(np.abs(lhs - (op.D(p + k) - op.D(p))))


def decomp(S):
    return dict(scalar=np.trace(S) / 4, g4=np.trace(g[3] @ S) / 4, g5=np.trace(g5 @ S) / 4,
                rest=np.max(np.abs(S - np.trace(S) / 4 * one - np.trace(g[3] @ S) / 4 * g[3])))


if __name__ == "__main__":
    Ns = [int(a) for a in sys.argv[1:]] or [16, 24, 32]
    pi = np.pi
    w = check_vertices(); print(f"(0) vertex formulas vs explicit gauged hop, max dev = {w:.2e}"); assert w < 1e-5
    ops = dict(W=wilson(), CB=wilson(M=0.0, name="central branch"), CBoff=wilson(M=0.5, name="Wilson M=0.5"),
               W2=wilson2(), HAT=wilson(cs=(0, 0, 1, 1), name="hat-Wilson (dirs 3,4 only)"),
               AN=wilson(M=0.0, cs=(1, 1, 1, 3), name="anisotropic one-link"), KW=karsten_wilczek(),
               NAIVE=wilson(r=0.0, M=0.0, name="naive"))
    for o in ops.values():
        e = ward(o); assert e < 1e-12, (o.name, e)
    print("    Ward identity holds for all operators")
    # zeros of D at the points used
    pts = dict(W=[0, 0, 0, 0], CB=[pi, pi, 0, 0], CBoff=[pi, pi, 0, 0], W2=[0, 0, 0, 0], HAT=[0, 0, 0, 0],
               AN=[0, 0, 0, pi], KW=[0, 0, 0, 0], NAIVE=[0, 0, 0, 0])
    for key in ops:
        if key != "CBoff":
            assert np.max(np.abs(ops[key].D(np.array(pts[key], dtype=float)))) < 1e-12, key
    res = {}
    for N in Ns:
        print(f"--- N = {N}")
        for key, o in ops.items():
            S, T, mx = sigma(o, pts[key], N, parts=True); d = decomp(S); res[(key, N)] = (S, T, mx, d)
            print(f"  {o.name:28s} scalar={d['scalar'].real:+.6f}  tadpole(scalar)={np.trace(T).real/4:+.6f}  "
                  f"Im g4-part={d['g4'].imag:+.6f}  other={d['rest']:.1e}  max|integrand scalar|={mx:.2e}")
    N = Ns[-1]; Np = Ns[-2] if len(Ns) > 1 else N
    sc = lambda key, n=N: res[(key, n)][3]['scalar'].real
    ref = 51.4347 / (16 * pi ** 2)
    print(f"(a) Wilson: Sigma(0)/g^2 = {sc('W'):.6f}; from-memory literature 51.4347/(16 pi^2) = {ref:.6f}; "
          f"tadpole {np.trace(res[('W', N)][1]).real / 4:.6f} = 2 Z0, Z0=0.154933")
    assert abs(sc('W') - ref) < 2e-4 and abs(np.trace(res[('W', N)][1]).real / 4 - 2 * 0.154933) < 2e-4
    assert np.max(np.abs(res[('CB', N)][0])) < 1e-10 and res[('CB', N)][2] > 1e-3
    print(f"(b) central branch: max|Sigma(p*)| = {np.max(np.abs(res[('CB', N)][0])):.1e} (full 4x4), "
          f"integrand not pointwise zero ({res[('CB', N)][2]:.2e}); at M=0.5: scalar = {sc('CBoff'):+.6f}")
    assert abs(sc('CBoff')) > 1e-2
    for key, lab in (('W2', '(c)'), ('HAT', '(d)'), ('AN', '(e)')):
        print(f"{lab} {ops[key].name}: scalar = {sc(key):+.6f}  (N={Np}: {sc(key, Np):+.6f})")
        assert abs(sc(key)) > 1e-2 and abs(sc(key) - sc(key, Np)) < 0.05 * abs(sc(key))
    c3 = res[('KW', N)][3]['g4'].imag
    print(f"(f) Karsten-Wilczek: Sigma(0) = i g4 c3, c3 = {c3:+.6f} = {c3 * 16 * pi ** 2:+.4f}/(16 pi^2); scalar = {sc('KW'):.1e}, "
          f"g5-part = {abs(res[('KW', N)][3]['g5']):.1e}   [from memory: |c3| = 29.53/(16 pi^2) = {29.5320 / (16 * pi ** 2):.6f}]")
    assert abs(c3) > 1e-2 and abs(sc('KW')) < 1e-10
    assert np.max(np.abs(res[('NAIVE', N)][0])) < 1e-10
    print("(g) naive: Sigma(0) = 0")
    q = 0.3; N0 = Ns[0]; cb = ops['CB']
    S1 = sigma(cb, [pi + q, pi, 0, 0], N0); S3 = sigma(cb, [pi, pi, q, 0], N0)
    a1 = (np.trace(g[0] @ S1) / 4).imag; a3 = (np.trace(g[2] @ S3) / 4).imag; w1 = (np.trace(S1) / 4).real; w3 = (np.trace(S3) / 4).real
    print(f"(h) central branch, q={q}, N={N0}: kinetic parts a1 = {a1:+.6f}, a3 = {a3:+.6f};  scalar parts {w1:+.6f}, {w3:+.6f}")
    assert abs(a1 + a3) < 1e-10 and abs(a1) > 1e-4 and abs(w1 + w3) < 1e-10 and abs(w1) > 1e-4
    print("ALL CHECKS PASSED")
