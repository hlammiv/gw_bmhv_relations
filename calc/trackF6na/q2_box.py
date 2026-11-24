"""q2: the gamma5-odd box (and triangle) of non-abelian theory B, colour-ordered.
 (1) N = 3 code: Khat = 0 triangle (sum of orientations) Bose symmetric with |C| = 1/12pi^2; one bulk leg
     F(lam = 0.5) = 0.7186193 (calc/trackF4); i.e. the generic-N code reproduces the abelian F4/F5 numbers
 (2) 4D box (all khat = 0): C4 tensor (4D log coefficient, per ordering) = 0 identically; quadrature convergence
 (3) Furry / charge conjugation at finite khat: reversed orientation of the odd box = - box (triangle: + triangle),
     so the odd box has colour factor tr(T^a T^b T^c T^d) - tr(T^d T^c T^b T^a)
 (4) colour-ordered (non-abelian) Ward identity on a leg with khat = 0 when the others carry Khat != 0:
     k1.A(1234) = -i [A3(2, 3, 4+1) - A3(1+2, 3, 4)]   (exact, regulated)
 (5) box ray limit: A(s v) -> A_4D + L_box(w), w_i = v_i.V/V^2, with the analytic scaling-region term
     L_box = 1/(32pi^2) (1/6) [ sum_pq D2_pq (w_(p,q] - 1/2) - (w1 - w2 + w3 - w4) tr(g5 g g g g) ]
     (D2_pq: l-contracted 6-gamma traces), corrections O(s^2 ln s); L_box is affine in w
 (6) L_box(w) = eps^{mu1..mu4} sum_i lambda_i w_i: lambda printed; L_box(1/4,..,1/4) = 0
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf6_common import amplitude, box_r, epscoef, w_of, trace_tensor, _terms, C4_tensor, EPS

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

w = 1.0
# ---------------------------------------------------------------- (1) triangle
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
def tri_full(ka, kb, kc, kh):
    """sum of the two orientations, indices (mu_a, mu_b, mu_c)."""
    A = amplitude(box_r([ka, kb, kc]), kh, w)
    B = amplitude(box_r([ka, kc, kb]), kh[[0, 2, 1]], w)
    return A + np.transpose(B, (0, 2, 1)), A, np.transpose(B, (0, 2, 1))
def epskk(a, b):
    return np.einsum('xyab,a,b->xy', EPS, a, b)
def coef(M, a, b):
    E = epskk(a, b); C = np.sum(M * E) / np.sum(E * E)
    return C, np.linalg.norm(M - C * E) / (abs(C) * np.linalg.norm(E))
def legs(Gm, ka, kb, kc):
    return np.array([coef(np.einsum('m,mxy->xy', ka, Gm), kb, kc)[0], coef(np.einsum('x,mxy->my', kb, Gm).T, kc, ka)[0],
                     coef(np.einsum('y,mxy->mx', kc, Gm), ka, kb)[0]])
Z3 = np.zeros((3, 1))
GPT, GPTa, GPTb = tri_full(k1, k2, k3, Z3)
cs = legs(GPT, k1, k2, k3)
check('(1) triangle, khat = 0: Bose symmetric, |C| = 1/12pi^2', np.allclose(cs, cs[0], rtol=1e-8) and abs(abs(cs[0]) * 12 * np.pi**2 - 1) < 1e-7,
      f'C/(i/12pi^2) = {np.round(cs * 12 * np.pi**2 / 1j, 9)}')
check('(1) the two orientations have equal odd parts (d^abc only)', np.abs(GPTa - GPTb).max() < 1e-10 * np.abs(GPTa).max())
G1, _, _ = tri_full(k1, k2, k3, np.array([[1.0], [0], [0]]))
F = legs(G1, k1, k2, k3)[0] / (3 * cs[0])
check('(1) one bulk leg lam = 0.5: F = 0.7186193 (trackF4)', abs(F - 0.7186193) < 3e-7, f'F = {F.real:.8f}')

# ---------------------------------------------------------------- (2) 4D box
check('(2) C4 (4D log-divergent odd coefficient per colour ordering) = 0 identically', np.abs(C4_tensor()).max() == 0)
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
Z4 = np.zeros((4, 1))
t0 = time.time()
A4 = amplitude(box_r(kb), Z4, w, order=9)
A4b = amplitude(box_r(kb), Z4, w, order=7)
nrm = np.abs(A4).max()
check('(2) 4D box finite, quadrature order 7 vs 9', np.abs(A4 - A4b).max() / nrm < 1e-6, f'{np.abs(A4-A4b).max()/nrm:.1e}  (|A| = {nrm:.4e}, {time.time()-t0:.0f}s)')

# ---------------------------------------------------------------- (3) Furry for the box at finite khat
khb = np.array([[0.5, 0.2, 0.0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3], [0.1, 0.3, -0.2]]) * 0.6
A = amplitude(box_r(kb), khb, w, order=7)
perm = [0, 3, 2, 1]
Ar = amplitude(box_r(kb[perm]), khb[perm], w, order=7)
Ar = np.transpose(Ar, np.argsort(perm))    # back to (mu1, mu2, mu3, mu4)
dev = np.abs(A + Ar).max() / np.abs(A).max()
check('(3) box: reversed orientation = - box at finite khat (odd part is C-odd)', dev < 1e-9, f'|A + A_rev|/|A| = {dev:.1e}, |A - A_rev|/|A| = {np.abs(A-Ar).max()/np.abs(A).max():.2f}')
A4r = np.transpose(amplitude(box_r(kb[perm]), Z4, w, order=7), np.argsort(perm))
check('(3) 4D box: reversed orientation = - box', np.abs(A4b + A4r).max() / nrm < 1e-9, f'{np.abs(A4b + A4r).max()/nrm:.1e}')

# ---------------------------------------------------------------- (4) non-abelian (colour-ordered) WI on a khat = 0 leg
for label, kh in (('legs 2,3,4 bulk (3 directions)', np.array([[0, 0, 0], [0.5, 0.2, 0.0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3]])),
                  ('only leg 4 bulk', np.array([[0.0], [0.0], [0.0], [0.8]]))):
    devs = []
    for (ob, ot) in ((6, 20), (9, 30)):
        A = amplitude(box_r(kb), kh, w, order=ob)
        lhs = np.einsum('m,mabc->abc', kb[0], A)
        # A3(2,3,4+1): legs (k2, k3, k4 + k1), khat (kh2, kh3, kh4 + kh1)
        Ta = amplitude(box_r([kb[1], kb[2], kb[3] + kb[0]]), np.array([kh[1], kh[2], kh[3] + kh[0]]), w, order=ot)
        Tb = amplitude(box_r([kb[1] + kb[0], kb[2], kb[3]]), np.array([kh[1] + kh[0], kh[2], kh[3]]), w, order=ot)
        rhs = -1j * (Ta - Tb)
        devs.append(np.abs(lhs - rhs).max() / np.abs(lhs).max())
    check(f'(4) colour-ordered WI on the 4D leg 1, {label} (quadrature-limited: falls with order)',
          devs[1] < 2e-6 and devs[1] < devs[0], f'rel dev {devs[0]:.1e} (box order 6) -> {devs[1]:.1e} (order 9), |lhs| = {np.abs(lhs).max():.3e}')

# ---------------------------------------------------------------- (5) box ray limits
s_ = np.zeros((1, 4, 4))
D2 = {}
for (S, R, L, pr) in _terms[4]:
    if len(S) == 2 and len(L) == 2:
        D2[S] = (-1j)**2 * trace_tensor(4, S, R, L, pr, s_)[0]
F4 = trace_tensor(4, (1, 2, 3, 4), [], [], [], s_)[0]
print('   eps-coefficients of D2_pq:', {S: np.round(epscoef(v)[0], 6) for S, v in D2.items()}, ' F:', epscoef(F4)[0])
def L_box(wv):
    out = 0
    for (p, q), v in D2.items():
        out = out + v * (wv[p:q].sum() - 0.5)
    out = out - (wv[0] - wv[1] + wv[2] - wv[3]) * F4
    return out / (32 * np.pi**2) / 6
lam = np.array([epscoef(L_box(np.eye(4)[i]))[0] for i in range(4)])
print('   L_box = eps x sum lambda_i w_i, lambda * 32 pi^2 * 6 =', np.round(lam * 32 * np.pi**2 * 6, 10))
check('(6) L_box(1/4,1/4,1/4,1/4) = 0 (cyclic covariance)', np.abs(L_box(np.full(4, 0.25))).max() < 1e-15)
check('(6) L_box is eps x (affine in w): lambda_i sum and linearity', np.abs(L_box(np.array([0.1, 0.2, 0.3, 0.4])) -
      sum(lam[i] * [0.1, 0.2, 0.3, 0.4][i] for i in range(4)) * EPS).max() < 1e-15)
rays = {'random (3 dir.)': np.array([[0.5, 0.2, 0.0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3], [0.1, 0.3, -0.2]]),
        'one bulk leg': np.array([[0.0], [0.0], [1.0], [0.0]]),
        'B-type (3 equal + 1)': np.array([[0.3, 0.1], [0.3, 0.1], [0.3, 0.1], [-0.2, 0.7]]),
        'near-cancelling V': np.array([[1.0, 0.0], [-0.5, 0.8], [-0.5, -0.8], [0.05, 0.1]])}
for name, v in rays.items():
    wv = w_of(v)
    Lp = L_box(wv)
    devs = []
    for s in (3e-2, 3e-3):
        A = amplitude(box_r(kb), s * v, w, order=7)
        devs.append(np.abs(A - A4b - Lp).max() / nrm)
    c, res = epscoef(A - A4b)
    check(f'(5) box ray limit {name}: w = {np.round(wv, 3)}', devs[1] < 2e-5 and devs[1] < devs[0] / 20,
          f'|A - A4D - L|/|A4D| = {devs[0]:.1e}, {devs[1]:.1e}; eps-coef measured {c.real:.6e} vs {epscoef(Lp)[0].real:.6e}')
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
