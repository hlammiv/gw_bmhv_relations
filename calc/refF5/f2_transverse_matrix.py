"""refF5/f2: explicit-matrix check (n = 1, 2) of the Feynman-gauge transverse factors printed in trackF_vertex.tex
Sec. 2, and of the operator Ward identity at fixed loop momentum.  Written from scratch (no calc/trackF2, trackF3).

State space per transverse direction j: boson levels 0..NB-1 (x) fermion {0,1}; states are numpy arrays of shape
(NB, 2) [n=1] or (NB, NB, 2, 2) [n=2]; operators are applied mode-wise (Jordan-Wigner sign for psi_2).
DD = sqrt(2w) sum_j (psi_j^dag a_j + psi_j a_j^dag), H = 2w (N_B + N_F) (diagonal, exact), c_j = psi_j^dag - psi_j,
E(v) = exp(i v.(a + a^dag)) (v in kappa units, v = khat/sqrt(2w)), built by expm on a larger truncation and cut.
Average: (4 pi sig)^(n/2) int d^n lhat/(2pi)^n e^{-s lhat^2} <0|chain|0>,  sig = s + (1-u1 u2)/(2w),  ell = lhat/sqrt(2w).
Formulas tested (X = exp[-kk/2 + kk d^2/(8 w sig)], d = u1 - u2):
  gg b=00: X;   gg b=11: X[n u1u2/(2 sig) + kk u1u2 d^2/(8 w sig^2)];   cc b=00: -n u1u2 X;
  cc b=11: X[-2n w u1u2 - n^2 u1^2u2^2/(2 sig) + 2 w kk u1u2 - kk u1u2 d^2/(2 sig) - n kk u1^2u2^2 d^2/(8 w sig^2)]
"""
import numpy as np
from scipy.linalg import expm

NB = 70
a1 = np.diag(np.sqrt(np.arange(1, NB)), 1)          # boson annihilator (NB x NB)
def Ebos(v, NBig=160):
    A = np.diag(np.sqrt(np.arange(1, NBig)), 1)
    return expm(1j * v * (A + A.T))[:NB, :NB]
psi = np.array([[0, 1], [0, 0]], float); Z = np.diag([1., -1.])

class Space:
    def __init__(self, n, w):
        self.n, self.w = n, w
        self.shape = (NB,) * n + (2,) * n
    def vac(self):
        v = np.zeros(self.shape, complex); v[(0,) * (2 * self.n)] = 1; return v
    def apply(self, op, j, v, kind):
        """kind 'b': boson op on mode j; 'f': fermion op on mode j with JW sign."""
        n = self.n
        ax = j if kind == 'b' else n + j
        out = np.moveaxis(np.tensordot(op, v, axes=([1], [ax])), 0, ax)
        if kind == 'f':
            for i in range(j):         # JW string Z on fermions i < j
                out = np.moveaxis(np.tensordot(Z, out, axes=([1], [n + i])), 0, n + i)
        return out
    def DD(self, v):
        r = np.sqrt(2 * self.w); out = 0
        for j in range(self.n):
            out = out + r * self.apply(psi.T, j, self.apply(a1, j, v, 'b'), 'f') \
                      + r * self.apply(psi, j, self.apply(a1.T, j, v, 'b'), 'f')
        return out
    def c(self, j, v):
        return self.apply(psi.T, j, v, 'f') - self.apply(psi, j, v, 'f')
    def evol(self, t, v):
        n = self.n
        nb = np.arange(NB); nf = np.arange(2)
        grids = np.meshgrid(*([nb] * n + [nf] * n), indexing='ij')
        return np.exp(-2 * self.w * t * sum(grids)) * v
    def E(self, vec, v, cache={}):
        for j in range(self.n):
            key = round(vec[j], 14)
            if key not in cache:
                cache[key] = Ebos(vec[j])
            v = self.apply(cache[key], j, v, 'b')
        return v

def chains(S, ell, kap, t1, t2):
    """returns dict of <0|chain|0> for the 8 Feynman chains (summed transverse index for cc)."""
    out = {}
    ket0 = S.E(-ell, S.vac())
    bra0 = S.E(-ell, S.vac())          # <0|E(ell) = (E(-ell)|0>)^dag
    for b in ((0, 0), (1, 1)):
        for typ in ('gg', 'cc'):
            idx = range(S.n) if typ == 'cc' else [None]
            val = 0
            for j in idx:
                v = ket0 if j is None else S.c(j, ket0)
                v = S.evol(t1, v)
                if b[1]: v = S.DD(v)
                v = S.E(kap, v)
                v = S.evol(t2, v)
                if b[0]: v = S.DD(v)
                if j is not None: v = S.c(j, v)
                val += np.vdot(bra0, v)
            out[(typ, b)] = val
    return out

def formulas(n, w, kk, s, t1, t2):
    u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2); d = u1 - u2
    sig = s + (1 - u1 * u2) / (2 * w)
    X = np.exp(-kk / 2 + kk * d**2 / (8 * w * sig))
    return {('gg', (0, 0)): X, ('gg', (1, 1)): X * (n * u1 * u2 / (2 * sig) + kk * u1 * u2 * d**2 / (8 * w * sig**2)),
            ('cc', (0, 0)): -n * u1 * u2 * X,
            ('cc', (1, 1)): X * (-2 * n * w * u1 * u2 - n**2 * u1**2 * u2**2 / (2 * sig) + 2 * w * kk * u1 * u2
                                 - kk * u1 * u2 * d**2 / (2 * sig) - n * kk * u1**2 * u2**2 * d**2 / (8 * w * sig**2))}

ok = True
def check(name, good):
    global ok
    ok &= bool(good); print(f"   {name}: {'OK' if good else 'FAIL'}", flush=True)

for n, w, kapv, (s, t1, t2), ngh in ((1, 1.0, [0.9], (0.5, 0.3, 0.7), 60), (1, 2.5, [1.3], (0.2, 0.6, 0.15), 60),
                                     (2, 1.0, [0.7, 0.5], (0.6, 0.35, 0.8), 36)):
    S = Space(n, w); kap = np.array(kapv); kk = kap @ kap
    u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2); sig = s + (1 - u1 * u2) / (2 * w)
    x, wx = np.polynomial.hermite.hermgauss(ngh)
    lh = x / np.sqrt(sig)                       # lhat nodes for weight e^{-sig lhat^2}
    tot = {}
    grid = np.array(np.meshgrid(*([lh] * n), indexing='ij')).reshape(n, -1).T
    wgt = np.prod(np.array(np.meshgrid(*([wx] * n), indexing='ij')).reshape(n, -1), axis=0)
    for L, W in zip(grid, wgt):
        f = np.exp(-s * (L @ L) + sig * (L @ L)) * W / sig**(n / 2)
        ch = chains(S, L / np.sqrt(2 * w), kap, t1, t2)
        for k, v in ch.items():
            tot[k] = tot.get(k, 0) + f * v
    norm = (4 * np.pi * sig)**(n / 2) / (2 * np.pi)**n
    F = formulas(n, w, kk, s, t1, t2)
    print(f"n={n} w={w} kappa={kapv} (s,t1,t2)=({s},{t1},{t2})")
    dev = 0
    for k in F:
        num = tot[k] * norm
        print(f"   {k}: matrix {num.real:+.12f} {num.imag:+.1e}i   formula {F[k]:+.12f}")
        dev = max(dev, abs(num - F[k]))
    check("tex Feynman transverse factors reproduced", dev < 1e-8)

# operator Ward identity at fixed loop momentum, n = 1 (truncation-safe matrix elements on low levels)
print("\noperator identity  E^{-1} DD E = DD + i khat.c  and  K.Gamma = D(p+k)E - E D(p)  (n = 1, low-level block)")
w = 1.3; S = Space(1, w); kh = 0.8
v = np.zeros(S.shape, complex); v[0, 0] = 0.3; v[1, 1] = -0.5j; v[2, 0] = 0.7; v[3, 1] = 0.2
lhs = S.E(np.array([-kh / np.sqrt(2 * w)]), S.DD(S.E(np.array([kh / np.sqrt(2 * w)]), v)))
rhs = S.DD(v) + 1j * kh * S.c(0, v)
d = np.max(np.abs(lhs - rhs)); print(f"   max dev {d:.1e}")
check("E^{-1} DD E = DD + i khat.c (sign of the transverse coupling fixes the routing)", d < 1e-10)
print("\nALL OK" if ok else "\nSOME FAILED")
raise SystemExit(0 if ok else 1)
