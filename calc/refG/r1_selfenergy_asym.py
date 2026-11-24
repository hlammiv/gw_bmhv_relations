"""Referee G, script 1: independent one-loop fermion self-energy, 4D, U(1), written from scratch.

Differences from the author's g3:
  * own derivation of the vertices (see referee report), Dirac-basis gamma matrices;
  * general covariant gauge (xi) available -> gauge-parameter independence of Sigma(p*) is a test of the vertices;
  * quadrature: k = x - (2/3) sin 2x + (1/12) sin 4x  (Jacobian (2/3)(1-cos 2x)^2, a different map from the author's),
    with a DIFFERENT number of points and a DIFFERENT arbitrary offset in every direction.  The grid then has
    no permutation, reflection or shift-by-pi symmetry, so a "symmetry zero" is not exact on the grid: it has to
    come out of the integral, at the rate at which generic values converge.
Operators: D(p) = C0 + sum_mu sum_n C[mu][n] e^{i n p_mu}; straight-path gauging.
  V_mu(p',p) = sum_n i C e^{i n (p+p')_mu/2} sin(n k_mu/2)/sin(k_mu/2),  k = p'-p
  T_mu(p;k)  = -(1/2) sum_n C e^{i n p_mu} sin^2(n k_mu/2)/sin^2(k_mu/2)
  Sigma(p)/g^2 = int_k Dph_{mu nu}(k) [ delta_{mu nu} T_mu(p;k) - V_mu(p,p+k) S(p+k) V_nu(p+k,p) ],
  Dph = [delta - (1-xi) kh_mu kh_nu / kh^2]/kh^2.
"""
import sys, time
import numpy as np

I2 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0 + 0j, -1])
# Dirac basis (the author uses a chiral basis)
gam = [np.kron(sy, s) for s in (sx, sy, sz)] + [np.kron(sz, I2)]
one = np.eye(4, dtype=complex)
for a in range(4):
    for b in range(4):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * one)
g5 = gam[0] @ gam[1] @ gam[2] @ gam[3]


def make(C0, hops):
    """hops: list over mu of dict n -> 4x4"""
    return dict(C0=np.asarray(C0, complex), H=hops)


def nn(vec_coef, sca):  # i vec_coef*gamma_mu sin p + sca_mu cos p
    return [{1: vec_coef[m] * gam[m] / 2 + sca[m] / 2, -1: -vec_coef[m] * gam[m] / 2 + sca[m] / 2} for m in range(4)]


def op_wilson(M, cs=(1, 1, 1, 1), r=1.0):
    return make(M * one, nn([1, 1, 1, 1], [-r * c * one for c in cs]))


def op_w2(r=1.0):
    H = nn([1, 1, 1, 1], [-2 * r * one] * 4)
    for m in range(4):
        H[m][2] = r / 4 * one; H[m][-2] = r / 4 * one
    return make(6 * r * one, H)


def rat(n, k):
    """sin(n k/2)/sin(k/2) with its limit at k = 0 mod 2 pi (needed only for the finite-volume sums of r2)"""
    s = np.sin(k / 2); small = np.abs(s) < 1e-12
    return np.where(small, n * np.cos(n * k / 2) * np.cos(k / 2), np.sin(n * k / 2) / np.where(small, 1.0, s))


def Dp(op, p):
    out = np.zeros(p.shape[:-1] + (4, 4), complex) + op['C0']
    for m in range(4):
        for n, c in op['H'][m].items():
            out = out + np.exp(1j * n * p[..., m])[..., None, None] * c
    return out


def V(op, m, pout, pin):
    k = (pout - pin)[..., m]; mid = (pout + pin)[..., m] / 2
    out = 0
    for n, c in op['H'][m].items():
        out = out + (1j * np.exp(1j * n * mid) * rat(n, k))[..., None, None] * c
    return out


def T(op, m, p, k):
    out = 0
    for n, c in op['H'][m].items():
        out = out + (-0.5 * np.exp(1j * n * p[m]) * rat(n, k[..., m]) ** 2)[..., None, None] * c
    return out


def integrand(op, p, k, xi=1.0):
    """k: (n,4). returns (n,4,4)"""
    p = np.asarray(p, float)
    kh = 2 * np.sin(k / 2); kh2 = np.sum(kh ** 2, axis=-1)
    S = np.linalg.inv(Dp(op, p + k))
    Vout = [V(op, m, p + 0 * k, p + k) for m in range(4)]      # fermion p+k -> p
    Vin = [V(op, m, p + k, p + 0 * k) for m in range(4)]       # fermion p -> p+k
    res = np.zeros(k.shape[:-1] + (4, 4), complex)
    for m in range(4):
        res += T(op, m, p, k) - Vout[m] @ S @ Vin[m]
    if xi != 1.0:
        # longitudinal part: photon momentum is +k at the 'in' vertex and -k at the 'out' vertex -> khat(-k) = -khat(k)
        L1 = sum(kh[:, m, None, None] * Vout[m] for m in range(4)); L2 = sum(kh[:, m, None, None] * Vin[m] for m in range(4))
        lt = sum((kh[:, m] ** 2)[:, None, None] * T(op, m, p, k) for m in range(4))
        res += -(1 - xi) * (lt - L1 @ S @ L2) / kh2[:, None, None]
    return res / kh2[:, None, None]


def nodes(N, off):
    x = (np.arange(N) + off) * 2 * np.pi / N
    return x - (2 / 3) * np.sin(2 * x) + np.sin(4 * x) / 12, (2 / 3) * (1 - np.cos(2 * x)) ** 2 / N


def sigma(op, p, Ns, offs, xi=1.0):
    ks, ws = zip(*[nodes(N, o) for N, o in zip(Ns, offs)])
    tot = np.zeros((4, 4), complex)
    K2, K3, K4 = np.meshgrid(ks[1], ks[2], ks[3], indexing='ij'); W3 = ws[1][:, None, None] * ws[2][None, :, None] * ws[3][None, None, :]
    rest = np.stack([K2.ravel(), K3.ravel(), K4.ravel()], axis=-1); w3 = W3.ravel()
    for i in range(Ns[0]):
        k = np.concatenate([np.full((rest.shape[0], 1), ks[0][i]), rest], axis=1)
        tot += ws[0][i] * np.einsum('a,aij->ij', w3, integrand(op, p, k, xi))
    return tot


def parts(S):
    d = dict(s=np.trace(S).real / 4, g5=abs(np.trace(g5 @ S)) / 4)
    d['vec'] = max(abs(np.trace(gam[m] @ S)) / 4 for m in range(4))
    d['rest'] = np.max(np.abs(S - np.trace(S) / 4 * one))
    return d


if __name__ == "__main__":
    pi = np.pi
    base = [int(a) for a in sys.argv[1:]] or [12, 20, 28]
    offs = (0.5, 0.37, 0.21, 0.63)         # arbitrary, all different, no node on a BZ corner
    cases = [
        ("Wilson M=4, p=0", op_wilson(4.0), [0, 0, 0, 0]),
        ("(1-cos)^2, p=0", op_w2(), [0, 0, 0, 0]),
        ("hat-Wilson (dirs 3,4), p=0", op_wilson(2.0, cs=(0, 0, 1, 1)), [0, 0, 0, 0]),
        ("anisotropic (1,1,1,3), p*=(0,0,0,pi)", op_wilson(0.0, cs=(1, 1, 1, 3)), [0, 0, 0, pi]),
        ("central branch M=0, p*=(pi,pi,0,0)", op_wilson(0.0), [pi, pi, 0, 0]),
        ("central branch M=0, p*=(0,pi,0,pi)", op_wilson(0.0), [0, pi, 0, pi]),
        ("M=0.5, p=(pi,pi,0,0)", op_wilson(0.5), [pi, pi, 0, 0]),
        ("central branch M=0 at NON-species corner (pi,0,0,0)", op_wilson(0.0), [pi, 0, 0, 0]),
    ]
    for name, op, p in cases[:5]:
        if "NON" not in name and "0.5" not in name:
            assert np.max(np.abs(Dp(op, np.array(p, float)))) < 1e-12, name
    # gauge-parameter independence on a small grid (tests vertices + two-photon term together)
    Ns = (12, 14, 16, 18)
    for name, op, p in (cases[0], cases[3], cases[4]):
        a = parts(sigma(op, p, Ns, offs, xi=1.0))['s']; b = parts(sigma(op, p, Ns, offs, xi=3.0))['s']
        print(f"[gauge] {name}: scalar xi=1 {a:+.6f}, xi=3 {b:+.6f}, diff {a-b:+.1e}")
    print("grid offsets", offs)
    for b0 in base:
        Ns = (b0, b0 + 2, b0 + 6, b0 + 10)
        print(f"--- grid {Ns}")
        for name, op, p in cases:
            t = time.time(); d = parts(sigma(op, p, Ns, offs))
            print(f"  {name:52s} scalar={d['s']:+.7f}  |g5|={d['g5']:.1e} |vec|={d['vec']:.1e} max|non-scalar|={d['rest']:.1e}  ({time.time()-t:.0f}s)", flush=True)
    print("reference (literature, see report for status): 51.43471/(16 pi^2) =", 51.43471 / (16 * pi ** 2))
