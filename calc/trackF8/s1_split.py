"""S1 (Track F8): the split alpha_c / alpha_M of the one-loop fermion self-energy pole of theory B, on heavy levels.

Why: at two loops the self-energy is a subgraph between ARBITRARY levels (internal lines carry the whole tower), so
two-loop renormalizability with delta Z2, delta omega needs the pole of Sigma to be the bulk-local operator
      Sigma_pole = -e^2 (4pi)^-2 (-2/n) [ alpha_K i pslash + alpha_c c.dhat + alpha_M X ],   X = dW.(psi^dag+psi),
on the whole transverse space.  F2 (b3) measured only <F1_singlet|Sigma|0>, i.e. alpha_M - alpha_c = 3 (D|0> = 0).
Here the element <psi_1^dag 0| Sigma | a_1^dag 0> (both level 1, vector states) measures alpha_M + alpha_c, since
      <psi_1^dag|c.dhat|a_1^dag> = <psi_1^dag|X|a_1^dag> = sqrt(w/2).
Prediction (d-dimensional QED residue with X as the mass, Feynman gauge): alpha_K = alpha_c = 1, alpha_M = 4,
so alpha_M + alpha_c = 5.  If alpha_c != alpha_K the bulk counterterm would not be delta Z2 x (kinetic) + delta omega.

Closed form (derived in the note, coherent-state chain, Feynman gauge, only the D-part of the numerator survives):
   <psi_1|Sigma^F|a_1^dag> = -e^2 (4pi)^(-2-n/2) sqrt(2w) K_FB(n),
   K_FB = int ds dt E_p u (s+t)^-2 (s+tau)^(-n/2) { (4 + (n-1)u)(1-y) + y },  y = tau/(2(s+tau)),
   u = e^{-2wt}, tau = (1-u)/2w, E_p = exp(-s t p^2/(s+t)).
Tests
 (a) the k-hat-averaged integrand (fixed s,t) against explicit Fock matrices at n = 1 and n = 2 (Jordan-Wigner fermions,
     truncated oscillators, Gauss-Hermite over khat in R^n), for <psi_1|.|a_1^dag> and, as a control of the brute-force
     code, for F2's singlet element <F_1|.|0> (b3 closed form).
 (b) pole: K_FB - K_ref converges for -2<n<2 (both sides of 0), with K_ref = Gamma(-n/2) int dx (x(1-x))^(n/2) g_n(x)
     (the u->1, tau->t integrand, p^2=1);  n K_ref -> -2 int g_0 = -5 exactly.  Control: F2's K_F -> -3 by the same route.
"""
import sys
import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm
from scipy.special import gamma as Gm, roots_hermite, roots_legendre
from scipy.integrate import quad

ok = True
def check(name, val, ref, tol):
    global ok
    good = abs(val - ref) <= tol * max(1.0, abs(ref)); ok &= good
    print(f"   {name}: {val:+.10f} vs {ref:+.10f}  diff {val-ref:+.1e}  {'OK' if good else 'FAIL'}", flush=True)

# ---------------------------------------------------------------- (a) brute force
def build(n, Nb, w):
    """operators on (bosons^n) x (fermions^n), fermions with Jordan-Wigner order 1..n."""
    a1 = sp.diags(np.sqrt(np.arange(1, Nb)), 1, format='csr')
    Ib = sp.identity(Nb, format='csr')
    f = sp.csr_matrix(np.array([[0., 1.], [0., 0.]]))       # annihilator on |0>,|1>
    Z = sp.csr_matrix(np.diag([1., -1.])); If = sp.identity(2, format='csr')
    def kron_list(lst):
        out = lst[0]
        for m in lst[1:]: out = sp.kron(out, m, format='csr')
        return out
    A = []; P = []
    for b in range(n):
        A.append(kron_list([a1 if c == b else Ib for c in range(n)] + [If] * n))
        P.append(kron_list([Ib] * n + [Z if c < b else (f if c == b else If) for c in range(n)]))
    x = [(A[b] + A[b].T) / np.sqrt(2 * w) for b in range(n)]
    dh = [np.sqrt(w / 2) * (A[b] - A[b].T) for b in range(n)]
    c = [P[b].T - P[b] for b in range(n)]
    X = sum(w * x[b] @ (P[b].T + P[b]) for b in range(n))
    D = sum(c[b] @ dh[b] for b in range(n)) + X
    NB = sum(A[b].T @ A[b] for b in range(n)); NF = sum(P[b].T @ P[b] for b in range(n))
    Hdiag = 2 * w * (NB + NF).diagonal()
    dim = Nb**n * 2**n
    vac = np.zeros(dim); vac[0] = 1.0
    # single-direction displacement exp(i k x_b) on the oscillator, embedded
    x1 = ((a1 + a1.T) / np.sqrt(2 * w)).toarray()
    return dict(A=A, P=P, c=c, X=X, D=D, H=Hdiag, vac=vac, x1=x1, Nb=Nb, n=n, dh=dh)

def apply_E(O, kvec, v):
    """E(khat) v = prod_b exp(i k_b x_b) v using the tensor structure."""
    n, Nb = O['n'], O['Nb']
    T = v.reshape([Nb] * n + [2**n])
    for b in range(n):
        Eb = expm(1j * kvec[b] * O['x1'])
        T = np.moveaxis(np.tensordot(Eb, T, axes=([1], [b])), 0, b)
    return T.reshape(-1)

def sigma_tilde(O, phiL, phiR, s, t, NG=22):
    """ int d^n k/(2pi)^n e^{-s k^2} <phiL| 4 E^dag D e^{-tH} E + sum_a c_a E^dag D e^{-tH} c_a E |phiR>  (Feynman, D part)"""
    n = O['n']; y, wy = roots_hermite(NG); k1 = y / np.sqrt(s); wk = wy / np.sqrt(s) / (2 * np.pi)
    eH = np.exp(-t * O['H'])
    tot = 0.0
    grids = np.meshgrid(*([np.arange(NG)] * n), indexing='ij')
    for idx in zip(*[g.ravel() for g in grids]):
        kv = k1[list(idx)]; wt = np.prod(wk[list(idx)])
        # 4D polarizations: 4 <phiL| E(-k) D e^{-tH} E(k) |phiR>
        v = apply_E(O, kv, phiR.astype(complex)); v = O['D'] @ (eH * v); v = apply_E(O, -kv, v)
        acc = 4 * np.vdot(phiL, v)
        for a in range(n):
            # order (right to left): E(k), c_a, e^{-tH}, D, E(-k), c_a
            v = apply_E(O, kv, phiR.astype(complex)); v = O['c'][a] @ v; v = eH * v; v = O['D'] @ v
            v = apply_E(O, -kv, v); v = O['c'][a] @ v
            acc += np.vdot(phiL, v)
        tot += wt * acc
    return tot

print("(a) k-hat averaged integrand at fixed proper times vs explicit Fock matrices")
w = 1.0
for n, Nb, (s, t) in ((1, 70, (1.3, 0.45)), (1, 70, (0.8, 1.1)), (2, 34, (1.6, 0.5))):
    O = build(n, Nb, w)
    u = np.exp(-2 * w * t); tau = (1 - u) / (2 * w); y = tau / (2 * (s + tau))
    pref = (4 * np.pi * (s + tau))**(-n / 2) * np.sqrt(2 * w) * u
    # element psi_1^dag 0 <- a_1^dag 0
    phiR = O['A'][0].T @ O['vac']; phiL = O['P'][0].T @ O['vac']
    bf = sigma_tilde(O, phiL, phiR, s, t)
    cf = pref * ((4 + (n - 1) * u) * (1 - y) + y)
    print(f"  n={n}, s={s}, t={t}:  imag part {abs(bf.imag):.1e}")
    check("<psi_1|Sigma~|a_1^dag> / closed form", bf.real / cf, 1.0, 2e-7)
    # control: F2 singlet element <F_1|Sigma~|0>, F_1 = psi^dag.a^dag |0>; b3 closed form (coefficient of psi.a e^{-rho a.a},
    # whose F_1 component has norm |F_1|^2 = n):  u sqrt(2w)[1 + (3+(n-1)u) tau/(2(s+tau))] (4pi(s+tau))^{-n/2} x n
    F1 = sum(O['P'][b].T @ (O['A'][b].T @ O['vac']) for b in range(n))
    bf0 = sigma_tilde(O, F1, O['vac'], s, t)
    cf0 = pref * (1 + (3 + (n - 1) * u) * y) * n
    check("<F_1|Sigma~|0> (F2/b3 control) / closed form", bf0.real / cf0, 1.0, 2e-7)
    # the D eigen-relations used in the note: <psi_1|c.dh|a_1^dag> = <psi_1|X|a_1^dag> = sqrt(w/2)
    cdh = sum(O['c'][b] @ O['dh'][b] for b in range(n))
    check("<psi_1|c.dhat|a_1^dag>/sqrt(w/2)", phiL @ (cdh @ phiR) / np.sqrt(w / 2), 1.0, 1e-12)
    check("<psi_1|X|a_1^dag>/sqrt(w/2)", phiL @ (O['X'] @ phiR) / np.sqrt(w / 2), 1.0, 1e-12)

# ---------------------------------------------------------------- (b) pole extraction
print("\n(b) pole of K_FB (alpha_M + alpha_c) and control K_F (alpha_M - alpha_c), p^2 = 1")
p2 = 1.0
hv = 0.1; vv = np.arange(-34.0, 34.0 + hv / 2, hv)           # logistic map: resolves the x -> 0, 1 layers
xg = 1 / (1 + np.exp(-vv)); wx = xg * (1 - xg) * hv
uT = np.arange(-45.0, 14.0, 0.05); Tg = np.exp(uT); hT = 0.05

def gFB(n, u, y): return (4 + (n - 1) * u) * (1 - y) + y
def gF(n, u, y): return n * (1 + (3 + (n - 1) * u) * y)      # F2's K_F (includes its explicit n)

def K_diff(n, w, g):
    """int ds dt [E u (s+t)^-2 (s+tau)^-n/2 g(n,u,y) - E (s+t)^-2-n/2 g(n,1,y0)],  s = xT, t = (1-x)T"""
    X = xg[:, None]; T = Tg[None, :]
    s = X * T; t = (1 - X) * T
    E = np.exp(-s * t * p2 / (s + t))
    u = np.exp(-2 * w * t); tau = -np.expm1(-2 * w * t) / (2 * w); y = tau / (2 * (s + tau)); y0 = t / (2 * (s + t))
    f = E * (u * (s + t)**-2 * (s + tau)**(-n / 2) * g(n, u, y) - (s + t)**(-2 - n / 2) * g(n, 1.0, y0))
    return np.sum(wx[:, None] * f * T * T) * hT            # ds dt = T dT dx, dT = T du

from scipy.special import beta as Bt
def K_ref(n, g):
    """exact: g(n,1,y0) is linear in x (y0=(1-x)/2) and int (x(1-x))^a (1-x) dx = B(a+1,a+1)/2"""
    g1 = g(n, 1.0, 0.0); g0 = g(n, 1.0, 0.5)            # values at x=1 and x=0
    # g = g1 + (g0-g1)(1-x)
    return Gm(-n / 2) * Bt(1 + n / 2, 1 + n / 2) * (g1 + 0.5 * (g0 - g1)) * p2**(n / 2)

for w in (0.3, 1.0, 5.0):
    print(f"  w/p^2 = {w}")
    for name, g, res, mult in (("K_FB", gFB, -5.0, True), ("K_F ", gF, -3.0, False)):
        vals = {n: K_diff(n, w, g) for n in (-0.2, -0.1, -0.05, -0.025, 0.025, 0.05, 0.1, 0.2)}
        # cubic (Lagrange through h, 2h, 4h, 8h) extrapolation to n = 0 from each side
        c4 = (64 / 21, -8 / 3, 2 / 3, -1 / 21)
        lo = sum(c * vals[-h] for c, h in zip(c4, (0.025, 0.05, 0.1, 0.2)))
        hi = sum(c * vals[h] for c, h in zip(c4, (0.025, 0.05, 0.1, 0.2)))
        print(f"     {name}: (K - K_ref)(n) = " + ", ".join(f"{vals[k]:+.5f}" for k in sorted(vals)))
        check(f"{name} remainder continuous through n=0 (n<0 vs n>0 cubic extrapolation)", lo, hi, 2e-3)
        if not mult: check(f"{name} remainder is O(n): value at n=0", 0.5 * (lo + hi), 0.0, 2e-3)
        # residue of the reference: n K_ref -> res
        nr = [(nn if mult else 1.0) * K_ref(nn, g) for nn in (-1e-4, 1e-4)]
        check(f"{name} residue  {'n*' if mult else ''}K_ref(n->0)", 0.5 * (nr[0] + nr[1]), res, 1e-6)
    # raw value at n = -0.6 vs ref + diff (consistency of the subtraction)
    n = -0.6
    X = xg[:, None]; T = np.exp(np.arange(-110.0, 14.0, 0.05))[None, :]
    s = X * T; t = (1 - X) * T; E = np.exp(-s * t / (s + t)); u = np.exp(-2 * w * t); tau = -np.expm1(-2 * w * t) / (2 * w)
    y = tau / (2 * (s + tau))
    raw = np.sum(wx[:, None] * E * u * (s + t)**-2 * (s + tau)**(-n / 2) * gFB(n, u, y) * T * T) * 0.05
    check("raw K_FB(n=-0.6) vs K_ref + diff (raw truncated at T=e^14: tail ~ T^-0.7)", raw, K_ref(n, gFB) + K_diff(n, w, gFB), 1e-4)

print("\nResult: residues -5 (alpha_M+alpha_c) and -3 (alpha_M-alpha_c) => alpha_c = 1 = alpha_K, alpha_M = 4 (Feynman):"
      "\n        the pole of Sigma on the level space is -e^2(4pi)^-2(-2/n)[ i pslash + c.dhat + 4X ] = d-dim QED with X as mass.")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
