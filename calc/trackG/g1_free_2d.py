"""Track G, script 1: free operators (2D unless stated), D(p) = i sigma_mu v_mu(p) + W(p), a = 1.

Checks (all asserted):
 (1) species tables (zeros of v at BZ corners, chirality chi = sign det dv, mass W) for Wilson, the central
     branch W = -r(cos p1 + cos p2) and the anisotropic 4D one-link operator; site parity D(p+Pi) = -D(p).
 (2) corner lemma: for W = -r sum_mu cos p_mu in d dims the massless corners are those with d/2 momenta = pi
     (2, 6, 20 for d = 2, 4, 6), and these are exactly the corners p* for which a permutation g has g p* = p* + Pi.
 (3) anomaly carried by the breaking term (Track E's definition, eq. (2) of trackE.tex, re-implemented):
     Wilson c = +1, central branch c = -2 = sum of chiralities of the two massless species.
 (4) R = g5{g5, D^{-1}} = 2W/(v^2+W^2): Wilson -> contact term 1 at p=0; central branch -> r(q2^2-q1^2)/q^2 at the
     species point (bounded, direction dependent, zero angular average, no contact term); position-space decay
     |x|^-2 (central branch) vs |x|^-4 (Wilson); overlap R = 1 exactly.
 (5) No-go A illustration in the 2+2 integer-dimension model of Track E: a breaking term that vanishes on the
     whole phat=0 sector leaves there a naive 2D operator with 4 species, sum chi = 0.
 (6) Yukawa one-loop additive mass  int W/(v^2+W^2) G  is strictly positive for W >= 0 however flat W is at p = 0
     (Wilson, (1-cos)^2, a bump that is identically zero for |p_mu| < pi/2), and zero on the central branch.
"""
import itertools
import numpy as np

r = 1.0
f = np.sin
ops = {
    "wilson": lambda p1, p2: 2 * r - r * (np.cos(p1) + np.cos(p2)),
    "central": lambda p1, p2: -r * (np.cos(p1) + np.cos(p2)),
}

# ---------------- (1) species ----------------
def species(W):
    out = []
    for z in itertools.product([0, np.pi], repeat=2):
        chi = int(np.sign(np.cos(z[0]) * np.cos(z[1])))
        out.append((z, chi, W(*z)))
    return out

print("(1) species (corner, chi, W)")
for name, W in ops.items():
    sp = species(W)
    print("   ", name, [(tuple(int(round(c / np.pi)) for c in z), chi, round(w, 12)) for z, chi, w in sp])
    assert sum(chi for _, chi, _ in sp) == 0                       # Poincare-Hopf
ml = [(z, chi) for z, chi, w in species(ops["central"]) if abs(w) < 1e-12]
assert len(ml) == 2 and all(chi == -1 for _, chi in ml)             # two massless species, same naive chirality
assert len([1 for z, chi, w in species(ops["wilson"]) if abs(w) < 1e-12]) == 1
rng = np.random.default_rng(0); P = rng.uniform(-np.pi, np.pi, (100, 2))
par = lambda W, p: np.max(np.abs(W(p[:, 0] + np.pi, p[:, 1] + np.pi) + W(p[:, 0], p[:, 1])))
assert par(ops["central"], P) < 1e-12 and par(ops["wilson"], P) > 1    # site parity: only the central branch
print("    site parity D(p+Pi) = -D(p): central branch yes, Wilson no")

# ---------------- (2) corner lemma ----------------
for d in (2, 4, 6):
    corners = list(itertools.product([1, -1], repeat=d))             # s_mu = cos p_mu
    massless = [s for s in corners if sum(s) == 0]
    fixed = [s for s in corners if any(tuple(s[i] for i in perm) == tuple(-x for x in s) for perm in itertools.permutations(range(d)))] if d < 6 \
        else [s for s in corners if sorted(s) == sorted(-x for x in s)]
    assert set(massless) == set(fixed)
    print(f"(2) d={d}: massless corners of the isotropic one-link operator = {len(massless)} = corners with g p* = p*+Pi")
    assert len(massless) == {2: 2, 4: 6, 6: 20}[d]
aniso = [s for s in itertools.product([1, -1], repeat=4) if s[0] + s[1] + s[2] + 3 * s[3] == 0]
assert len(aniso) == 2; print("    anisotropic 4D W = -r(c1+c2+c3+3c4): massless corners", aniso)

# ---------------- (3) anomaly coefficient (Track E definition) ----------------
def mul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0*b0 + a1*b1 + a2*b2 + a3*b3, a0*b1 + b0*a1 + 1j*(a2*b3 - a3*b2),
            a0*b2 + b0*a2 + 1j*(a3*b1 - a1*b3), a0*b3 + b0*a3 + 1j*(a1*b2 - a2*b1))

def Tnu(W, q, N):
    n = (np.arange(N) + 0.5) * 2 * np.pi / N - np.pi
    p1, p2 = np.meshgrid(n, n, indexing='ij')
    def S(a, b):
        v1, v2, w = np.sin(a), np.sin(b), W(a, b); nn = v1**2 + v2**2 + w**2
        return (w / nn, -1j * v1 / nn, -1j * v2 / nn, 0 * v1)
    def V(nu, a, b):                      # dD/dp_nu ; W = M - r sum cos  ->  dW = r sin
        pn = a if nu == 0 else b; z = np.zeros_like(a, dtype=complex)
        comp = [r * np.sin(pn) + z, z, z, z]; comp[1 + nu] = 1j * np.cos(pn) + z
        return tuple(comp)
    out = []
    for nu in range(2):
        Ws = W(p1, p2) + W(p1 + q[0], p2 + q[1])
        pr = mul(mul(S(p1, p2), V(nu, p1 + q[0] / 2, p2 + q[1] / 2)), S(p1 + q[0], p2 + q[1]))
        out.append(-np.sum(Ws * 2 * pr[3]) / N**2)
    return np.array(out)

def coeff(W, kq, N):
    q = 2 * np.pi * kq / N
    Ta = Tnu(W, np.array([q, 0.0]), N); Tb = Tnu(W, np.array([0.0, q]), N)
    return 0.5 * (Ta[1] / (-1j * q / np.pi) + Tb[0] / (1j * q / np.pi))

for name, want in (("wilson", 1.0), ("central", -2.0)):
    vals = [coeff(ops[name], 8, N).real for N in (256, 512, 1024)]
    print(f"(3) anomaly coefficient of the breaking term, {name}: {['%.5f' % v for v in vals]} -> {want:+.0f}")
    assert abs(vals[-1] - want) < 0.02 and abs(vals[-1] - want) < abs(vals[0] - want) + 1e-9

# ---------------- (4) R ----------------
Rf = lambda W, p1, p2: 2 * W(p1, p2) / (np.sin(p1)**2 + np.sin(p2)**2 + W(p1, p2)**2)
th = np.linspace(0, 2 * np.pi, 720, endpoint=False); eps = 1e-4
Rw = Rf(ops["wilson"], eps * np.cos(th), eps * np.sin(th))
Rc = Rf(ops["central"], np.pi + eps * np.cos(th), eps * np.sin(th))
assert np.max(np.abs(Rw - 1)) < 1e-6
assert np.max(np.abs(Rc - r * (np.sin(th)**2 - np.cos(th)**2))) < 1e-6 and abs(np.mean(Rc)) < 1e-9
print("(4) R near the massless point: Wilson -> 1 (contact term);  central branch -> r(q2^2-q1^2)/q^2, angular mean 0")
def decay(W, N=1024):
    n = (np.arange(N)) * 2 * np.pi / N + np.pi / N * 0.5          # offset grid avoids the species points
    p1, p2 = np.meshgrid(n, n, indexing='ij')
    Rx = np.fft.ifft2(Rf(W, p1, p2))                               # |R(x)| up to a phase from the offset
    xs = np.array([8, 16, 32, 64]); a = np.array([np.sqrt(np.mean(np.abs(Rx[x-1:x+2, 0:3])**2)) for x in xs])
    return np.polyfit(np.log(xs), np.log(a), 1)[0]
ew, ec = decay(ops["wilson"]), decay(ops["central"])
print(f"    position-space decay exponents of R: Wilson {ew:.2f} (expect -4), central branch {ec:.2f} (expect -2)")
assert abs(ew + 4) < 0.5 and abs(ec + 2) < 0.3
# overlap, free 2D: D_ov = 1 + A/sqrt(A^dag A), A = D_W - 1  ->  R = 1 exactly
p = rng.uniform(-np.pi, np.pi, (200, 2)); s1, s2 = np.sin(p[:, 0]), np.sin(p[:, 1]); w = 1 - np.cos(p[:, 0]) - np.cos(p[:, 1])
nrm = np.sqrt(s1**2 + s2**2 + w**2); Wo = 1 + w / nrm; v2o = (s1**2 + s2**2) / nrm**2
assert np.max(np.abs(2 * Wo / (v2o + Wo**2) - 1)) < 1e-12
print("    overlap: R = 1 exactly")

# ---------------- (5) No-go A in the 2+2 model ----------------
s0 = np.eye(2); sg = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0])]
gbar = [np.kron(sg[0], s0), np.kron(sg[1], s0)]; ghat = [np.kron(sg[2], sg[0]), np.kron(sg[2], sg[1])]
g5 = np.kron(sg[2], s0); G = np.kron(sg[2], sg[2])
Dchi = lambda pb: sum(1j * gbar[m] * np.sin(pb[m]) for m in range(2))
E_naive = lambda ph: sum(1j * ghat[a] * np.sin(ph[a]) for a in range(2))
E_wil = lambda ph: sum((1 - np.cos(ph[a])) for a in range(2)) * np.eye(4)
for E in (E_naive, E_wil):
    assert np.allclose(E([0.0, 0.0]), 0) and np.allclose(g5 @ E([0.3, 1.1]), E([0.3, 1.1]) @ g5)   # evanescent, commutes with g5
assert np.allclose(G @ E_naive([0.3, 1.1]) + E_naive([0.3, 1.1]) @ G, 0)                           # grading kept by the naive form
assert not np.allclose(G @ E_wil([0.3, 1.1]) + E_wil([0.3, 1.1]) @ G, 0)                            # ... not by the Wilson form
zs = [z for z in itertools.product([0, np.pi], repeat=2) if np.allclose(Dchi(z), 0)]
assert len(zs) == 4 and sum(int(np.sign(np.cos(z[0]) * np.cos(z[1]))) for z in zs) == 0
print("(5) 2+2 model: breaking term = 0 on the whole phat=0 sector; restricted operator is naive: 4 species, sum chi = 0")

# ---------------- (6) Yukawa one-loop additive mass ----------------
def bump(p):
    c = 1 - np.cos(p)                       # in [0,2]; zero identically for c < 1 (|p| < pi/2), C-infinity
    return np.where(c > 1, np.exp(-1.0 / np.maximum(c - 1, 1e-300)), 0.0) * np.e
Wd = {
    "wilson": ops["wilson"],
    "(1-cos)^2": lambda a, b: r * ((1 - np.cos(a))**2 + (1 - np.cos(b))**2),
    "bump (W=0 for |p_mu|<pi/2)": lambda a, b: r * (bump(a) + bump(b)),
}
def madd(W, p0, N, mu2=0.25):
    n = (np.arange(N) + 0.5) * 2 * np.pi / N - np.pi
    k1, k2 = np.meshgrid(n, n, indexing='ij')
    w = W(p0[0] + k1, p0[1] + k2); den = np.sin(p0[0] + k1)**2 + np.sin(p0[1] + k2)**2 + w**2
    Gs = 1 / (4 * np.sin(k1 / 2)**2 + 4 * np.sin(k2 / 2)**2 + mu2)
    return np.sum(w / den * Gs) / N**2, np.max(np.abs(w / den * Gs))
print("(6) Yukawa: int_k W/(v^2+W^2)(p*+k) G(k), scalar mass^2 = 0.25")
for name, W in Wd.items():
    assert abs(W(0.0, 0.0)) < 1e-14 and abs(W(1.0, -1.2)) < (1e-14 if name.startswith("bump") else 1e9)
    v = [madd(W, (0, 0), N)[0] for N in (256, 512)]
    print(f"    {name:28s} {v[1]:.6f}"); assert v[1] > 1e-2 and abs(v[0] - v[1]) < 1e-3 * v[1]
v, mx = madd(ops["central"], (np.pi, 0), 512)
print(f"    {'central branch at (pi,0)':28s} {v:.1e}  (max |integrand| {mx:.2f})"); assert abs(v) < 1e-12 and mx > 0.1
print("ALL CHECKS PASSED")
