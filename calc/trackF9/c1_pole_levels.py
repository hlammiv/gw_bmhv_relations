"""c1 (Track F9): the ultraviolet (pole) operator of the one-loop fermion self-energy of theory B on the WHOLE low
level block, at the integrand level (input of the delta-omega x d_i cancellation, Track F8 Sec. 4, item (c)).

Feynman gauge, n = 1 (explicit Fock matrices: boson truncated at NB, one fermion).  With photon proper time s and
fermion proper time t, after the Gaussian khat integral, the transverse operators in Sigma are
   N_D(s,t) = int dkh e^{-s kh^2} sum_M V^M(kh) DD e^{-tH} V^M(-kh)   (4 x 4D polarizations + transverse c),
   N_1(s,t) = int dkh e^{-s kh^2} E e^{-tH} E^dag,      N_c(s,t) = int dkh e^{-s kh^2} c E e^{-tH} c E^dag.
Heat-kernel locality (flat limit w s, w t -> 0 on states of bounded level) predicts, as OPERATORS,
   N_D -> g [(4+n) X + (2+n) s/(s+t) c.d],   N_1 -> g 1,   N_c -> -n g 1,   g = (pi/(s+t))^{n/2},
with X = w xhat (psi^dag + psi), c.d = DD - X.  After int ds dt (s+t)^{-2} ... this is the pole operator
delta Z2 D(p) + delta_X X with alpha_c = alpha_K = 1, alpha_M = 4 at n -> 0 (S1 measured two matrix elements).
Here: all matrix elements on levels <= L simultaneously; deviation must vanish linearly in eps = w (s+t).
Also: the antisymmetric candidate Y = w xhat c has zero overlap.
The khat integral is done exactly in the eigenbasis of xhat: (E M E^dag)_{xy} = e^{i kh (x-y)} M_xy.
usage: python3 -I c1_pole_levels.py
"""
import numpy as np

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


w, NB, L = 1.0, 700, 4
b = np.diag(np.sqrt(np.arange(1, NB)), 1)
f = np.array([[0., 1.], [0., 0.]])
Ib, If = np.eye(NB), np.eye(2)
A = np.kron(b, If); Psi = np.kron(Ib, f)
xh_b = (b + b.T) / np.sqrt(2 * w)
xe, U = np.linalg.eigh(xh_b)
DD = np.sqrt(2 * w) * (Psi.T @ A + Psi @ A.T)
X = w * np.kron(xh_b, f + f.T)
Y = w * np.kron(xh_b, f.T - f)
cd = DD - X
c = np.kron(Ib, f.T - f)
Hd = 2 * w * (np.kron(np.diag(np.arange(NB)), If) + np.kron(Ib, f.T @ f)).diagonal()
low = np.where(Hd <= 2 * w * L + 1e-9)[0]
UU = np.kron(U, If)
# low-block columns of UU^T restricted
UL = UU[low, :]                       # (nlow, dim): <low|x-basis>


def smear(M, s):
    """int dkh e^{-s kh^2} E M E^dag on the low block."""
    Mx = UU.T @ M @ UU
    xx = np.repeat(xe, 2)
    G = np.sqrt(np.pi / s) * np.exp(-(xx[:, None] - xx[None, :]) ** 2 / (4 * s))
    return UL @ (G * Mx) @ UL.T


def blk(M):
    return M[np.ix_(low, low)]


def rel(Aa, Bb):
    return np.abs(Aa - Bb).max() / np.abs(Bb).max()


n = 1
rows = []
for ratio in (1.0, 3.0, 1 / 3.0):
    prev = None
    for eps in (0.16, 0.08, 0.04, 0.02):
        t = eps / (1 + ratio) / w; s = ratio * t
        h = np.exp(-t * Hd)
        MD = DD * h[None, :]
        ND = smear(4 * MD + c @ MD @ c, s)
        N1 = smear(np.diag(h), s)
        Nc = smear(c @ np.diag(h) @ c, s)
        g = np.sqrt(np.pi / (s + t))
        pred = g * ((4 + n) * blk(X) + (2 + n) * s / (s + t) * blk(cd))
        dD = rel(ND, pred); d1 = rel(N1, g * np.eye(len(low))); dc = rel(Nc, -n * g * np.eye(len(low)))
        # least-squares coefficients of X, c.d, Y in N_D / g
        basis = np.stack([blk(X).ravel(), blk(cd).ravel(), blk(Y).ravel()], 1)
        coef = np.linalg.lstsq(basis, (ND / g).ravel(), rcond=None)[0]
        rows.append((ratio, eps, dD, d1, dc, coef))
        print(f's/t={ratio:.3f} eps={eps}: max|N_D - pred|/max|pred| = {dD:.3e}; N_1: {d1:.3e}; N_c: {dc:.3e}; '
              f'fit N_D/g = {coef[0]:.4f} X + {coef[1]:.4f} c.d + {coef[2]:+.1e} Y  (pred {4 + n}, {(2 + n) * s / (s + t):.4f}, 0)',
              flush=True)
        if prev is not None:
            check(f's/t={ratio:.3f} eps={eps}: deviations fall ~linearly (ratio to previous in [0.35, 0.7])',
                  all(0.35 < x / y < 0.7 for x, y in zip((dD, d1, dc), prev)),
                  ' '.join(f'{x / y:.3f}' for x, y in zip((dD, d1, dc), prev)))
        prev = (dD, d1, dc)
    ca, cb = rows[-2][5], rows[-1][5]
    ext = 2 * cb - ca                                   # Richardson (linear in eps) from eps = 0.04, 0.02
    check(f's/t={ratio:.3f}: Richardson-extrapolated coefficients = (4+n, (2+n)s/(s+t), 0) to 1%',
          abs(ext[0] - (4 + n)) < 0.05 and abs(ext[1] - (2 + n) * ratio / (1 + ratio)) < 0.03 and abs(ext[2]) < 1e-10,
          f'X: {ext[0]:.4f} (pred {4 + n}), c.d: {ext[1]:.4f} (pred {(2 + n) * ratio / (1 + ratio):.4f})')
    check(f's/t={ratio:.3f}: at eps=0.02 all {len(low)}x{len(low)} elements (levels <= {L}) within 12% of the pole operator; no Y',
          prev[0] < 0.12 and abs(rows[-1][5][2]) < 1e-10, f'{prev[0]:.3e}')
# symmetry: N_D real symmetric on the block (excludes Y, as Ref10 found for the integrated Sigma)
check('N_D real symmetric on the low block', np.abs(ND - ND.T).max() < 1e-10 * np.abs(ND).max())
print('\nall passed' if not fails else f'\nFAILED: {fails}')
raise SystemExit(1 if fails else 0)
