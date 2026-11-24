"""refF10 / r3: referee check of Track F8 S1 (the -5 residue of <psi_1^dag 0|Sigma|a_1^dag 0>, Feynman gauge).

Own code: Fock/JW matrices with fermions first (as in r1), x-eigenbasis displacement, khat average by a
Gauss-Hermite rule in each direction built here.  Integrand at fixed proper times (s = photon, t = fermion):
   Sig~(s,t) = int d^n khat/(2pi)^n e^{-s khat^2} [ 4 E(-k) DD e^{-tH} E(k) + sum_a c_a E(-k) DD e^{-tH} c_a E(k) ]
(DD part; the 4D Gaussian gives pi^2 (s+t)^-2 E_p).
 (a) <F|Sig~|B> vs the note's closed form  u sqrt(2w) (4pi(s+tau))^{-n/2} [(4+(n-1)u)(1-y) + y],  n = 1, 2.
 (b) the reversed element <B|Sig~|F> (must equal <F|Sig~|B>: Sigma's DD part is real symmetric).  The two measured
     elements are blind to X = w xhat.cbar versus Y = w xhat.c (they agree on states with no fermion); Y is real
     antisymmetric, so (b) is what excludes it.
 (c) the residue: UV limit of the closed form gives n K_FB -> -2 int_0^1 [3 - (1-x)] dx = -5 (analytic, printed),
     and the finite remainder R(0) = (K_FB - K_ref)(n=0) computed DIRECTLY at n = 0 (no extrapolation; the n = 0
     integrand of K_FB - K_ref is absolutely convergent), with a different quadrature (Gauss-Legendre in x on
     a tanh map, trapezoid in log T), against the note's -2.0926624, -4.0438666, -7.5454001.
 (d) independent control: the F2 element <F_1|Sig~|0> gives -3 by the same route (UV limit) [C4].
"""
import sys
import numpy as np
from scipy.special import roots_hermite, roots_legendre

ok = True
def check(name, val, ref, tol):
    global ok
    good = abs(val - ref) <= tol * max(1.0, abs(ref)); ok &= good
    print(f"   {name}: {val:+.10f} vs {ref:+.10f}  {'PASS' if good else 'FAIL'}", flush=True)

def fock(n, Nb, w):
    I2 = np.eye(2); Zs = np.diag([1.0, -1.0]); f = np.array([[0.0, 1.0], [0.0, 0.0]])
    Ib = np.eye(Nb); a = np.diag(np.sqrt(np.arange(1.0, Nb)), 1)
    def K(ms):
        out = np.array([[1.0]])
        for m in ms: out = np.kron(out, m)
        return out
    psi = [K([Zs if c > b else (f if c == b else I2) for c in range(n)] + [Ib] * n) for b in range(n)]
    A = [K([I2] * n + [a if c == b else Ib for c in range(n)]) for b in range(n)]
    c = [p.T - p for p in psi]; cb = [p.T + p for p in psi]
    x = [(Ab + Ab.T) / np.sqrt(2 * w) for Ab in A]
    dh = [np.sqrt(w / 2) * (Ab - Ab.T) for Ab in A]       # d/dx in the oscillator basis
    X = sum(w * x[b] @ cb[b] for b in range(n))
    DD = sum(c[b] @ dh[b] for b in range(n)) + X
    H = DD @ DD
    Nop = sum(p.T @ p for p in psi) + sum(Ab.T @ Ab for Ab in A)
    vac = np.zeros(H.shape[0]); vac[0] = 1.0
    ev, U = np.linalg.eigh((a + a.T) / np.sqrt(2 * w))
    return dict(n=n, Nb=Nb, psi=psi, A=A, c=c, X=X, DD=DD, H=H, N=np.diag(Nop), vac=vac, eig=(ev, U),
                Ycross=sum(w * x[b] @ c[b] for b in range(n)))

def E_apply(O, kv, vec):
    """E(khat) vec, with the tensor layout (fermions 2^n) x (boson_1) x ... x (boson_n)."""
    ev, U = O['eig']; n, Nb = O['n'], O['Nb']
    T = vec.reshape([2**n] + [Nb] * n)
    for b in range(n):
        Eb = (U * np.exp(1j * kv[b] * ev)) @ U.T
        T = np.moveaxis(np.tensordot(Eb, T, axes=([1], [1 + b])), 0, 1 + b)
    return T.reshape(-1)

def sig_tilde(O, s, t, cols, NG=20):
    """columns Sig~ @ e for the given list of vectors (matrix-vector only)."""
    n = O['n']
    yh, wh = roots_hermite(NG); kq = yh / np.sqrt(s); wq = wh / np.sqrt(s) / (2 * np.pi)
    eH = np.exp(-t * 2 * w * O['N'])      # exact spectrum H = 2wN (DD^2 checked below)
    out = [np.zeros(len(c), dtype=complex) for c in cols]
    grid = np.array(np.meshgrid(*([np.arange(NG)] * n), indexing='ij')).reshape(n, -1).T
    for idx in grid:
        kv = kq[idx]; wt = np.prod(wq[idx])
        for j, c0 in enumerate(cols):
            v = E_apply(O, kv, c0.astype(complex)); r = 4 * E_apply(O, -kv, O['DD'] @ (eH * v))
            for ca in O['c']:
                vv = E_apply(O, kv, c0.astype(complex)); vv = ca @ vv; vv = O['DD'] @ (eH * vv)
                r = r + ca @ E_apply(O, -kv, vv)
            out[j] += wt * r
    return out

w = 1.0
print("(a,b) fixed proper-time integrand, own Fock code")
for n, Nb, (s, t) in ((1, 70, (1.3, 0.45)), (1, 70, (0.5, 2.0)), (2, 20, (1.6, 0.5))):
    O = fock(n, Nb, w)
    # sanity: DD^2 = 2wN on low states
    low = np.where(O['N'] <= 4)[0]
    err = np.max(np.abs((O['H'] - np.diag(2 * w * O['N']))[np.ix_(low, low)]))
    print(f"  n={n} s={s} t={t}: max|DD^2 - 2wN| on N<=4 = {err:.1e}")
    B = O['A'][0].T @ O['vac']; F = O['psi'][0].T @ O['vac']
    F1 = sum(O['psi'][b].T @ (O['A'][b].T @ O['vac']) for b in range(n))
    lowcut = 4 if n == 1 else 1
    low = np.where(O['N'] <= lowcut)[0]
    basis = [np.eye(len(O['N']))[i] for i in low]
    cols = sig_tilde(O, s, t, [B, F, O['vac']] + basis, NG=(20 if n == 1 else 14))
    SB, SF, S0 = cols[0], cols[1], cols[2]
    u = np.exp(-2 * w * t); tau = (1 - u) / (2 * w); y = tau / (2 * (s + tau))
    cf = u * np.sqrt(2 * w) * (4 * np.pi * (s + tau))**(-n / 2) * ((4 + (n - 1) * u) * (1 - y) + y)
    FB = F @ SB; BF = B @ SF
    check("<F|S~|B> / closed form", (FB / cf).real, 1.0, 1e-7)
    check("<B|S~|F> / <F|S~|B>  (symmetry; excludes w xhat.c)", (BF / FB).real, 1.0, 1e-9)
    print(f"     <F|X|B> = {F @ O['X'] @ B:+.6f}, <F|Y|B> = {F @ O['Ycross'] @ B:+.6f}, <B|X|F> = {B @ O['X'] @ F:+.6f}, <B|Y|F> = {B @ O['Ycross'] @ F:+.6f}")
    Sblk = np.array([cols[3 + j][low] for j in range(len(low))]).T
    asym = np.max(np.abs(Sblk - Sblk.T)); imag = np.max(np.abs(Sblk.imag))
    print(f"     low block N<={lowcut} ({len(low)} states): max|S~ - S~^T| = {asym:.1e}, max|Im S~| = {imag:.1e}, max|S~| = {np.max(np.abs(Sblk)):.2e}")
    ok &= asym < 1e-9 and imag < 1e-9
    cf0 = u * np.sqrt(2 * w) * (4 * np.pi * (s + tau))**(-n / 2) * (1 + (3 + (n - 1) * u) * y) * n
    check("<F_1|S~|0> / F2 closed form", ((F1 @ S0) / cf0).real, 1.0, 1e-7)

print("\n(c) residues from the UV limit u->1, tau->t, y->(1-x)/2 at n=0:")
xs, wxs = roots_legendre(200); xs = 0.5 * (xs + 1); wxs = 0.5 * wxs
gFB0 = 3 * (1 - (1 - xs) / 2) + (1 - xs) / 2       # (4 + (n-1)u)(1-y)+y at n=0, u=1
gF0 = 1.0                                          # K_F: n(1 + ...): residue n * (-2/n) * int (1 + (3-1)*y) ... see below
print(f"   n K_FB -> -2 int g = {-2*np.sum(wxs*gFB0):+.12f}   (note: -5)")
gF = 1 + 2 * (1 - xs) / 2                          # 1 + (3 + (n-1)) y at n = 0
print(f"   K_F    -> -2 int g = {-2*np.sum(wxs*gF):+.12f}   (C4: -3)")
check("residue K_FB", -2 * np.sum(wxs * gFB0), -5.0, 1e-12)
check("residue K_F", -2 * np.sum(wxs * gF), -3.0, 1e-12)

print("\n(c') finite remainder R(0) = (K_FB - K_ref)(n = 0), direct, p^2 = 1")
# x on a tanh-sinh-like map to resolve both endpoints; log T trapezoid
vv = np.linspace(-6, 6, 1601); hv = vv[1] - vv[0]
xg = 0.5 * (1 + np.tanh(0.5 * np.pi * np.sinh(vv)))
wx = 0.25 * np.pi * np.cosh(vv) / np.cosh(0.5 * np.pi * np.sinh(vv))**2 * hv
lT = np.arange(-40.0, 25.0, 0.02); Tg = np.exp(lT); hT = 0.02
def R0(w):
    X = xg[:, None]; T = Tg[None, :]
    s = X * T; t = (1 - X) * T
    Ep = np.exp(-s * t / (s + t))
    u = np.exp(-2 * w * t); tau = -np.expm1(-2 * w * t) / (2 * w); y = tau / (2 * (s + tau)); y0 = t / (2 * (s + t))
    g = lambda uu, yy: (4 - uu) * (1 - yy) + yy
    f = Ep * (u * (s + t)**-2 * g(u, y) - (s + t)**-2 * g(1.0, y0))
    return np.sum(wx[:, None] * f * T * T) * hT
# the n->0 finite part of K_ref itself: K_ref = Gamma(-n/2) B(1+n/2,1+n/2) [3+n-(2+n)/4] -> -5/n + c_ref
for w_, ref in ((0.3, -2.0926624), (1.0, -4.0438666), (5.0, -7.5454001)):
    r = R0(w_)
    check(f"R(0) at w/p^2 = {w_}", r, ref, 3e-6)
print("\nALL PASS" if ok else "\nSOME FAIL")
sys.exit(0 if ok else 1)
