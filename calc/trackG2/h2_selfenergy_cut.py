"""J12 / Track G2, script 3: one-loop additive mass of the zero-in-a-neighbourhood Wilson fermion, 4D U(1), Feynman gauge.

Operator:  D[U] = D_naive[U] + f(-Delta[U]),  -Delta[U] the covariant (scalar) Wilson Laplacian, f = cut-out Wilson
(common.CutWilson): f(lam) = (r/2) lam S((lam-lam0)/(lam1-lam0)), identically zero for lam = phat^2 <= lam0.
Free: W(p) = 0 for phat^2 <= lam0 (exactly chirally symmetric there), Wilson term for phat^2 >= lam1, one species.

Vertices of f(-Delta[U]) (Daleckii-Krein; -Delta is spin-trivial and diagonal in momentum at U = 1):
  one photon      V^W_mu(p',p) = f[lam',lam] * 2 sin((p+p')_mu/2)
  contracted two-photon (photon k, fermion p -> p+k -> p)
                  T^W_mu(p;k)  = f'(lam_p) cos p_mu + f[lam_p, lam_{p+k}, lam_p] (2 sin(p_mu + k_mu/2))^2
  Sigma = g^2 int_k G(k) sum_mu [T_mu - V_mu(p,p+k) S(p+k) V_mu(p+k,p)]  (conventions of calc/trackG/g3).

Claims tested (asserts):
 (0) Daleckii-Krein vertices vs numerical expansion of f(-Delta[U]) for an explicit 2D gauged Laplacian (first-order
     matrix, second-order diagonal) and Ward identity sum_mu khat_mu V^W_mu(p+k,p) = f(lam_{p+k}) - f(lam_p).
 (a) engine: with f linear (= Wilson) the scalar part of Sigma(0)/g^2 is 0.325715 (trackG g3; hep-lat/0211036).
 (b) cut-out Wilson (lam0, lam1) = (0.5, 2), (1, 3), (0.1, 1): the scalar part of Sigma(0)/g^2 is non-zero, O(1/a),
     stable under the grid (N, N'); its integrand vanishes for every loop momentum with phat^2 <= lam0
     (fermion at p+k inside the neighbourhood) - the mass comes from loop momenta where W != 0.
 (0b) end to end, 2D 8x8: Sigma(0) from the explicit gauged operator (numerical g-derivatives of D[e^{igA}]) averaged
     exactly over Gaussian A (Feynman gauge, mode sum) equals the vertex-formula sum on the same lattice.
 (b') tadpole identity at p = 0: sum_mu T^W_mu(0;k) = f(lam_k)/lam_k + (d-1) f'(0); (Z_N) forces f'(0) = 0, so the
     (d-1) f'(0) Z0 part of the Wilson tadpole (3 x 0.0775 = 0.232) is absent; limit lam1 -> 0 is 0.3257 - 0.2324 = 0.0933.
 (c) the scalar part is gauge-parameter independent: the longitudinal (xi) part of Sigma_scalar(0) vanishes
     (tests the two-photon vertex including the divided-difference term).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "trackG"))
import numpy as np
from common import CutWilson, LinearF, laplacian_2d
import g3_selfenergy_4d as g3

one = g3.one
naive = g3.wilson(r=0.0, M=0.0, name="naive")


def lam(p):
    return np.sum(4 * np.sin(p / 2) ** 2, axis=-1)


def sigma(cw, N, p=(0, 0, 0, 0), longitudinal=False):
    x = (np.arange(N) + 0.5) * 2 * np.pi / N
    kk = x - 0.5 * np.sin(2 * x); jj = 1 - np.cos(2 * x)
    p = np.asarray(p, dtype=float); lp = lam(p)
    K2, K3, K4 = np.meshgrid(kk, kk, kk, indexing='ij'); J3 = jj[:, None, None] * jj[None, :, None] * jj[None, None, :]
    tot = np.zeros((4, 4), dtype=complex); totL = np.zeros((4, 4), dtype=complex); inside = 0.0
    for i in range(N):
        k = np.stack([np.full_like(K2, kk[i]), K2, K3, K4], axis=-1); q = p + k
        w = jj[i] * J3 / N ** 4
        khat = 2 * np.sin(k / 2); k2 = np.sum(khat ** 2, axis=-1)
        lq = lam(q)
        D = naive.D(q) + cw.f(lq)[..., None, None] * one
        S = np.linalg.inv(D)
        d1a = cw.dd1(lq, lp)                       # f[lam_q, lam_p] (symmetric)
        d2 = cw.dd2_aca(lp + 0 * lq, lq)           # f[lam_p, lam_q, lam_p]
        fpp = cw.fp(np.array([lp]))[0]
        Vin, Vout, Tst, L1 = [], [], [], []
        for mu in range(4):
            s = 2 * np.sin(p[mu] + k[..., mu] / 2)           # L1_mu(p,q) = L1_mu(q,p)
            L1.append(s)
            Vin.append(naive.V(mu, q, p + 0 * k) + (d1a * s)[..., None, None] * one)    # vertex p -> q
            Vout.append(naive.V(mu, p + 0 * k, q) + (d1a * s)[..., None, None] * one)   # vertex q -> p
            Tst.append(naive.tad(mu, p, k) + (fpp * np.cos(p[mu]) + 0 * k[..., 0])[..., None, None] * one)
        integ = 0
        for mu in range(4):
            integ = integ + Tst[mu] + (d2 * L1[mu] ** 2)[..., None, None] * one - Vout[mu] @ S @ Vin[mu]
        integ = integ / k2[..., None, None]
        tot += np.einsum('abc,abcij->ij', w, integ)
        sc = np.einsum('abcii->abc', integ).real / 4
        m = lq <= cw.lam0
        if np.any(m):
            inside = max(inside, np.max(np.abs(sc[m])))
        if longitudinal:
            Vk_in = sum(khat[..., mu, None, None] * Vin[mu] for mu in range(4))
            Vk_out = sum(khat[..., mu, None, None] * Vout[mu] for mu in range(4))
            L1k = sum(khat[..., mu] * L1[mu] for mu in range(4))
            Tk = sum(khat[..., mu, None, None] ** 2 * Tst[mu] for mu in range(4)) + (d2 * L1k ** 2)[..., None, None] * one
            integL = (Tk - Vk_out @ S @ Vk_in) / (k2 ** 2)[..., None, None]
            totL += np.einsum('abc,abcij->ij', w, integL)
    return tot, totL, inside


def check_vertices_2d(cw):
    rng = np.random.default_rng(11); L = 6; V = L * L
    A = 0.3 * rng.normal(size=(2, L, L))
    def Lap(gc):
        return laplacian_2d(np.exp(1j * gc * A))
    def F(gc):
        ev, vec = np.linalg.eigh(Lap(gc)); return (vec * cw.f(ev)) @ vec.conj().T
    mom = 2 * np.pi * np.arange(L) / L
    P = np.array([(a, b) for a in mom for b in mom]); X = np.array([(a, b) for a in range(L) for b in range(L)])
    Fm = np.exp(1j * X @ P.T) / np.sqrt(V)
    h = 1e-3
    tr = lambda M: Fm.conj().T @ M @ Fm
    L1 = tr((Lap(h) - Lap(-h)) / (2 * h)); L2 = tr((Lap(h) + Lap(-h) - 2 * Lap(0)) / (2 * h * h))
    F1 = tr((F(h) - F(-h)) / (2 * h)); F2 = tr((F(h) + F(-h) - 2 * F(0)) / (2 * h * h))
    lp = lam(P)
    # analytic L1(p',p) = sum_mu 2 sin((p+p')_mu/2) A~_mu(p'-p),  A~_mu(k) = sum_x A_mu(x) e^{-ik(x+mu/2)} / V
    def At(mu, kv):
        sh = np.array([0.5, 0.0]) if mu == 0 else np.array([0.0, 0.5])
        return np.sum(A[mu].reshape(-1) * np.exp(-1j * (X + sh) @ kv)) / V
    dev_L1 = 0
    for a in range(V):
        for b in range(V):
            kv = P[a] - P[b]
            form = sum(2 * np.sin((P[a][mu] + P[b][mu]) / 2) * At(mu, kv) for mu in range(2))
            dev_L1 = max(dev_L1, abs(L1[a, b] - form))
    dd1 = cw.dd1(lp[:, None] + 0 * lp[None, :], lp[None, :] + 0 * lp[:, None])
    dev1 = np.max(np.abs(F1 - dd1 * L1))
    dev2 = 0
    for a in range(V):
        pred = cw.fp(np.array([lp[a]]))[0] * L2[a, a] + np.sum(cw.dd2_aca(lp[a] + 0 * lp, lp) * L1[a, :] * L1[:, a])
        dev2 = max(dev2, abs(F2[a, a] - pred))
    return dev_L1, dev1, dev2, np.max(np.abs(F1)), np.max(np.abs(np.diag(F2)))


s1 = np.array([[0, 1], [1, 0]], dtype=complex); s2 = np.array([[0, -1j], [1j, 0]]); sg = [s1, s2]

def end_to_end_2d(cw, L=8):
    """one-loop Sigma(0) on an L^2 lattice two ways: explicit gauged operator + exact Gaussian mode sum, and the
    momentum-space vertex formula (finite sum over k != 0); Feynman gauge, G = 1/khat^2."""
    V = L * L; idx = lambda a, b: (a % L) * L + (b % L)
    def Dop(A, gc):
        U = np.exp(1j * gc * A)
        D = np.zeros((2 * V, 2 * V), dtype=complex)
        for a in range(L):
            for b in range(L):
                i = idx(a, b)
                for mu, (da, db) in enumerate(((1, 0), (0, 1))):
                    j = idx(a + da, b + db); u = U[mu, a, b]
                    D[2*i:2*i+2, 2*j:2*j+2] += sg[mu] / 2 * u
                    D[2*j:2*j+2, 2*i:2*i+2] += -sg[mu] / 2 * np.conj(u)
        ev, vec = np.linalg.eigh(laplacian_2d(U))
        return D + np.kron((vec * cw.f(ev)) @ vec.conj().T, np.eye(2))
    mom = 2 * np.pi * np.arange(L) / L
    P = np.array([(a, b) for a in mom for b in mom]); X = np.array([(a, b) for a in range(L) for b in range(L)])
    F = np.kron(np.exp(1j * X @ P.T) / np.sqrt(V), np.eye(2))      # columns: (momentum, spin)
    D0 = F.conj().T @ Dop(np.zeros((2, L, L)), 0.0) @ F
    S = {}
    for q in range(1, V):
        S[q] = np.linalg.inv(D0[2*q:2*q+2, 2*q:2*q+2])
    # covariance of A_mu(x) (link variable), Feynman gauge, k != 0
    khat2 = np.sum(4 * np.sin(P / 2) ** 2, axis=1)
    Cx = np.zeros((V, V))
    for k in range(1, V):
        Cx += np.cos((X[:, None, :] - X[None, :, :]) @ P[k]) / khat2[k] / V
    c, e = np.linalg.eigh(Cx)
    h = 1e-3; tot = np.zeros((2, 2), dtype=complex)
    for mu in range(2):
        for j in range(V):
            if c[j] < 1e-12: continue
            A = np.zeros((2, L, L)); A[mu] = (np.sqrt(c[j]) * e[:, j]).reshape(L, L)
            Dp, Dm, Dz = Dop(A, h), Dop(A, -h), Dop(A, 0.0)
            D1 = F.conj().T @ ((Dp - Dm) / (2 * h)) @ F; D2 = F.conj().T @ ((Dp + Dm - 2 * Dz) / (2 * h * h)) @ F
            Q = D2[0:2, 0:2] - sum(D1[0:2, 2*q:2*q+2] @ S[q] @ D1[2*q:2*q+2, 0:2] for q in range(1, V))
            tot += Q
    # momentum-space formula
    tot2 = np.zeros((2, 2), dtype=complex); lp = 0.0
    for k in range(1, V):
        q = P[k]; lq = khat2[k]
        Sq = S[k]
        d1 = cw.dd1(np.array([lq]), np.array([lp]))[0]; d2 = cw.dd2_aca(np.array([lp]), np.array([lq]))[0]; fp0 = cw.fp(np.array([lp]))[0]
        for mu in range(2):
            s = 2 * np.sin(q[mu] / 2)
            Vin = 1j * sg[mu] * np.cos(q[mu] / 2) + d1 * s * np.eye(2)
            Vout = 1j * sg[mu] * np.cos(q[mu] / 2) + d1 * s * np.eye(2)
            T = fp0 * np.eye(2) + d2 * s * s * np.eye(2)         # naive tadpole at p = 0 is zero
            tot2 += (T - Vout @ Sq @ Vin) / lq / V
    return tot, tot2


if __name__ == "__main__":
    Ns = [int(a) for a in sys.argv[1:]] or [16, 24]
    cases = [("cut (0.5,2)", CutWilson(0.5, 2.0)), ("cut (1,3)", CutWilson(1.0, 3.0)), ("cut (0.1,1)", CutWilson(0.1, 1.0)),
             ("cut (0.02,0.2)", CutWilson(0.02, 0.2))]
    for name, cw in cases[:1]:
        dL, d1, d2, s1, s2 = check_vertices_2d(cw)
        print(f"(0) {name}: 2D explicit expansion: |L1 - formula| = {dL:.1e}; |F1 - f[l',l] L1| = {d1:.1e} (scale {s1:.2f}); "
              f"|F2(p,p) - DK| = {d2:.1e} (scale {s2:.2f})")
        assert dL < 1e-6 and d1 < 1e-5 and d2 < 1e-4 * max(1, s2)
    rng = np.random.default_rng(5); cw = cases[0][1]
    for _ in range(5):
        pp = rng.uniform(-np.pi, np.pi, 4); kk = rng.uniform(-np.pi, np.pi, 4)
        lhs = sum(2 * np.sin(kk[mu] / 2) * cw.dd1(np.array([lam(pp + kk)]), np.array([lam(pp)]))[0] * 2 * np.sin(pp[mu] + kk[mu] / 2) for mu in range(4))
        assert abs(lhs - (cw.f(lam(pp + kk)) - cw.f(lam(pp)))) < 1e-8
    print("    Ward identity for V^W holds")
    for name, cw in (("linear (Wilson)", LinearF()), ("cut (0.5,2)", CutWilson(0.5, 2.0))):
        a, b = end_to_end_2d(cw)
        print(f"(0b) 2D 8x8 end-to-end, {name}: Sigma(0) scalar from explicit gauged operator + exact Gaussian mode sum = "
              f"{np.trace(a).real / 2:+.8f}, from the vertex formulas = {np.trace(b).real / 2:+.8f}, max dev {np.max(np.abs(a - b)):.1e}")
        assert np.max(np.abs(a - b)) < 1e-6
    for name, cw in (("linear", LinearF()), ("cut (0.5,2)", cw)):
        for _ in range(5):
            kk = rng.uniform(-np.pi, np.pi, 4); lk = lam(kk)
            tsum = sum(cw.fp(np.array([0.0]))[0] + cw.dd2_aca(np.array([0.0]), np.array([lk]))[0] * (2 * np.sin(kk[mu] / 2)) ** 2 for mu in range(4))
            assert abs(tsum - (cw.f(lk) / lk + 3 * cw.fp(np.array([0.0]))[0])) < 1e-7
    print("(b') tadpole identity sum_mu T^W_mu(0;k) = f(lam_k)/lam_k + (d-1) f'(0) holds; f'(0) = 0 for every cut-out f")
    res = {}
    for N in Ns:
        S, SL, ins = sigma(LinearF(), N)
        res[("lin", N)] = S[0, 0].real
        print(f"--- N = {N}:  linear f (Wilson): scalar Sigma(0)/g^2 = {np.trace(S).real / 4:+.6f}")
        for name, cw in cases:
            S, SL, ins = sigma(cw, N, longitudinal=(name == cases[0][0]))
            sc = np.trace(S).real / 4; res[(name, N)] = sc
            extra = f"  longitudinal scalar = {np.trace(SL).real / 4:+.1e}" if name == cases[0][0] else ""
            print(f"    {name:12s}: scalar Sigma(0)/g^2 = {sc:+.6f}   max|scalar integrand| for phat^2(k) <= lam0: {ins:.1e}"
                  f"   g5 part {abs(np.trace(g3.g5 @ S)) / 4:.1e}{extra}")
            assert ins < 1e-12 and abs(np.trace(g3.g5 @ S)) < 1e-10
            if name == cases[0][0]:
                assert abs(np.trace(SL).real / 4) < 2e-3 * abs(sc)
    N, Np = Ns[-1], Ns[0]
    assert abs(np.trace(sigma(LinearF(), N)[0]).real / 4 - 0.325715) < 3e-4
    for name, cw in cases:
        a, b = res[(name, N)], res[(name, Np)]
        assert abs(a) > 0.05 and abs(a - b) < 0.01 * abs(a), (name, a, b)
    lim = 0.325715 - 3 * 0.5 * 0.154933
    print(f"(b') lam1 -> 0 limit predicted 0.325715 - 3 (r/2) Z0 = {lim:.4f}; cut (0.02,0.2) gives {res[('cut (0.02,0.2)', N)]:.4f}")
    assert abs(res[('cut (0.02,0.2)', N)] - lim) < 0.005
    print("ALL CHECKS PASSED")
