"""refF8 / r4: G x U(1) mixed sector with the TRUE theory-B amplitudes on rays whose w equals the rule weights.
For width ratio rho = eps_B^2/eps_G^2 the rule weights are (Gaussian regression)
   box (G,G,G,B): w_G = 1/(rho+3), w_B = rho/(rho+3);   triangle (G,G,B): w_G = 1/(rho+2), w_B = rho/(rho+2)
(merged legs alpha (x) A are G fields with the G profile).  A ray with v_i = w_i (n = 1) has w(v) = w.  At s -> 0
the theory-B amplitudes on that ray are the rule's 4D functional (affinity of L); here they are evaluated at finite
s = 2e-3 (and 6e-3 for the extrapolation check), not through the analytic L's.
 G-anomaly at order A A B alpha (colour y tr(T^a T^b T^c), alpha = leg 0, A^b = leg 1, A^c = leg 2, B = leg 3):
   sum over the 3 positions of B of  D4(alpha, X, Y, Z) = -i k_alpha.A4 + A3(Z+alpha, X, Y) - A3(alpha+X, Y, Z)
   (the B-merged triangles cancel pairwise; kept anyway).
 B-anomaly at order A A A beta (B = leg 0 contracted): sum over orderings of -i k_B.A4 (no merged terms), colour
   y tr(T^a T^b T^c): f-part = antisymmetric part under (b c) exchange of the G legs.
 Local mixed-box term X(rho): f-projected eps coefficient of sum_{B positions} [A(rule w) - A_4D], units 1/32pi^2;
   claim X = 16 w_B - 4 (12, 0, -4 at rho = inf, 1, 0) i.e. tau_box = 1 - w_B = 3/(rho+3).
 Mixed-triangle local term: per orientation A3 - A_PT = c_tri eps(...), tau_tri measured as the position of the
   eps(k_G - k_G') coefficient between rho = inf and rho = 0.
"""
import os, sys, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rf8_common import Amp, EPS

OB = int(sys.argv[1]) if len(sys.argv) > 1 else 8
S = float(sys.argv[2]) if len(sys.argv) > 2 else 2e-3
box = Amp(4, OB); tri = Amp(3, 26)
fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

k4 = np.array([[-0.37, 0.22, 0.31, 0.08], [0.15, -0.41, 0.26, -0.33], [0.29, 0.18, -0.12, 0.45]]); k4 = np.vstack([k4, -k4.sum(0)])
types = ['G', 'G', 'G', 'B']           # leg 0 = alpha / A^a, 1 = A^b, 2 = A^c, 3 = B

def wrule(tps, rho):
    if np.isinf(rho):
        x = np.array([1.0 if t == 'B' else 0.0 for t in tps])
    else:
        x = np.array([rho if t == 'B' else 1.0 for t in tps])
    return x / x.sum()

cache = {}
def A4(order, rho):
    """colour-ordered box for the leg order 'order'; computed for the cyclic rotation that starts with leg 0 and
    rotated back (cyclic covariance of the trace), so only the 6 alpha-first orderings are evaluated."""
    order = tuple(order)
    r = order.index(0)
    can = order[r:] + order[:r]
    key = ('4', can, rho)
    if key not in cache:
        kk = k4[list(can)]
        w = wrule([types[i] for i in can], rho)
        cache[key] = (box(kk, S * w[:, None]) if np.any(w != 0) else box(kk))
    A = cache[key]
    # A has axes in 'can' order; we need axes in 'order' order: order[j] = can[(j - r) mod 4] ... axis j of result
    # = axis of can where can[i] = order[j]
    return np.transpose(A, [can.index(l) for l in order])

def A3(legs, kk, tps, rho):
    """legs: tuple label for caching; kk: (3,4) momenta; tps: types."""
    key = ('3', legs, rho)
    if key not in cache:
        w = wrule(tps, rho)
        cache[key] = tri(kk, S * w[:, None])
    return cache[key]

def D4(order, rho):
    """alpha = order[0] (must be leg 0); indices returned in leg order (order[1], order[2], order[3])."""
    a, X, Y, Z = order
    t1 = -1j * np.tensordot(k4[a], A4(order, rho), axes=([0], [0]))
    # A3(Z+alpha, X, Y): merged leg type = type of Z (alpha (x) Z has Z's profile: G if Z is G; if Z = B the
    # merged field alpha.B has... alpha is a G parameter with G profile phi_G times B's: treat as in the rule: G x B
    # product field has profile phi_G phi_B; these terms cancel against A3(alpha+B, ...) exactly, so any consistent
    # choice is fine -- use the same choice in both places)
    def mtype(t):
        return 'M' + t
    ka = np.array([k4[Z] + k4[a], k4[X], k4[Y]])
    Ta = A3(('Z+a', Z, X, Y), ka, [types[Z], types[X], types[Y]], rho)
    Ta = np.transpose(Ta, (1, 2, 0))
    kb = np.array([k4[a] + k4[X], k4[Y], k4[Z]])
    Tb = A3(('a+X', X, Y, Z), kb, [types[X], types[Y], types[Z]], rho)
    return t1 + Ta - Tb

def G_anom(rho):
    tot = 0
    for order in ((0, 1, 2, 3), (0, 3, 1, 2), (0, 1, 3, 2)):
        D = D4(order, rho)
        inv = [list(order[1:]).index(l) for l in (1, 2, 3)]
        tot = tot + np.transpose(D, inv)
    return tot          # indices (b, c, B)

def B_anom(rho):
    """B = leg 3 contracted; G legs 0,1,2; orderings with B first: (3, x, y, z) over perms of (0,1,2) / cyclic.
    Returns (f-part, d-part) as tensors with indices (leg0, leg1, leg2)."""
    out = {}
    for perm in itertools.permutations((0, 1, 2)):
        order = (3,) + perm
        T = -1j * np.tensordot(k4[3], A4(order, rho), axes=([0], [0]))
        inv = [list(perm).index(l) for l in (0, 1, 2)]
        out[perm] = np.transpose(T, inv)
    # colour: tr(B T^x T^y T^z) = y tr(T^x T^y T^z); cyclic class of (0,1,2) vs (0,2,1)
    even = sum(out[p] for p in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))
    odd = sum(out[p] for p in ((0, 2, 1), (2, 1, 0), (1, 0, 2)))
    return even - odd, even + odd

A4D = {o: box(k4[list(o)]) for o in itertools.permutations(range(4)) if o[0] == 0}
print('   4D boxes done', flush=True)
def Xbox(rho):
    """f-projected eps coefficient (units 1/32pi^2) of sum over B positions of the local box term (orderings with
    leg 0 first; G cyclic class (0,1,2) minus (0,2,1)); indices mapped to eps^{a b c B}."""
    tot = 0
    for order, sgn in (((0, 1, 2, 3), 1), ((0, 1, 3, 2), 1), ((0, 3, 1, 2), 1), ((0, 2, 1, 3), -1), ((0, 2, 3, 1), -1), ((0, 3, 2, 1), -1)):
        L = A4(order, rho) - A4D[order]
        inv = [list(order).index(l) for l in (0, 1, 2, 3)]
        tot = tot + sgn * np.transpose(L, inv)
    c = np.sum(tot * EPS) / 24
    return c * 32 * np.pi**2, np.linalg.norm(tot - c * EPS) / (abs(c) * np.sqrt(24) + 1e-300)

kt = np.array([k4[0], k4[1], k4[2] + k4[3]])     # mixed triangle G(0) G(1) B(2)
APT = tri(kt)
def tri_local(rho):
    L = tri(kt, S * wrule(['G', 'G', 'B'], rho)[:, None]) - APT
    # fit eps^{mu nu rho sigma}(a k0 + b k1)_sigma
    B0 = np.einsum('mnrs,s->mnr', EPS, kt[0]); B1 = np.einsum('mnrs,s->mnr', EPS, kt[1])
    M = np.array([[np.sum(B0 * B0), np.sum(B0 * B1)], [np.sum(B1 * B0), np.sum(B1 * B1)]])
    ab = np.linalg.solve(M, [np.sum(L * B0), np.sum(L * B1)])
    return ab * 32 * np.pi**2, np.linalg.norm(L - ab[0] * B0 - ab[1] * B1) / np.linalg.norm(L)

rhos = [1.0, np.inf, 0.0, 0.5, 2.0]
G = {}; Bf = {}; X = {}; Tl = {}
for rho in rhos:
    t0 = time.time()
    G[rho] = G_anom(rho)
    Bf[rho] = B_anom(rho)
    X[rho] = Xbox(rho)
    Tl[rho] = tri_local(rho)
    wB = wrule(types, rho)[3]
    print(f'   rho = {rho}: |G-anom AAB alpha| = {np.abs(G[rho]).max():.3e}; |B-anom AAA beta| f {np.abs(Bf[rho][0]).max():.3e}, d {np.abs(Bf[rho][1]).max():.1e};'
          f' X_box = {X[rho][0].real:.5f} (16 w_B - 4 = {16 * wB - 4:.5f}, non-eps resid {X[rho][1]:.1e}); tri local (a,b) = {np.round(Tl[rho][0].real, 5)} ({time.time()-t0:.0f}s)', flush=True)

ref = np.abs(G[1.0]).max()
check('(1) G-anomaly A A B alpha vanishes at rho = inf (eps_G = 0)', np.abs(G[np.inf]).max() < 3e-4 * ref, f'{np.abs(G[np.inf]).max() / ref:.1e} of rho=1')
check('(1) G-anomaly A A B alpha vanishes at rho = 0 (eps_B = 0)', np.abs(G[0.0]).max() < 3e-4 * ref, f'{np.abs(G[0.0]).max() / ref:.1e} of rho=1')
for rho in (0.5, 2.0):
    pred = (rho / ((rho + 2) * (rho + 3))) / (1 / 12)
    r = np.sum(G[rho] * G[1.0]) / np.sum(G[1.0] * G[1.0])
    check(f'(2) G-anomaly(rho = {rho}) / G-anomaly(1) = [rho/((rho+2)(rho+3))]/(1/12)', abs(r - pred) < 1e-3 * abs(pred),
          f'{r.real:.6f} vs {pred:.6f}; shape resid {np.linalg.norm(G[rho] - r * G[1.0]) / np.linalg.norm(G[rho]):.1e}')
# locality / normalisation of G-anomaly at rho = 1: fit c eps^{mu B b c} k_alpha
E = np.einsum('mBbc,m->bcB', EPS, k4[0])
c1 = np.sum(G[1.0] * E) / np.sum(E * E)
print(f'   G-anomaly(rho=1) = c eps^(mu B b c) k_alpha,mu with c*32pi^2 = {c1 * 32 * np.pi**2:.6f}, resid {np.linalg.norm(G[1.0] - c1 * E) / np.linalg.norm(G[1.0]):.1e}')
refB = np.abs(Bf[1.0][0]).max()
check('(3) B-anomaly A A A beta (f-part) vanishes at rho = 0', np.abs(Bf[0.0][0]).max() < 3e-4 * refB, f'{np.abs(Bf[0.0][0]).max() / refB:.1e}')
check('(3) d-parts vanish identically', max(np.abs(Bf[r][1]).max() for r in rhos) < 1e-10 * refB)
for rho in rhos:
    wB = wrule(types, rho)[3]
    tb = (12 - X[rho][0].real) / 16
    ta = (Tl[np.inf][0] - Tl[rho][0]) / (Tl[np.inf][0] - Tl[0.0][0])
    print(f'   rho = {rho}: tau_box measured {tb:.6f} (3/(rho+3) = {3 / (rho + 3) if np.isfinite(rho) else 0:.6f});'
          f' tau_tri measured {np.round(ta.real, 6)} (2/(rho+2) = {2 / (rho + 2) if np.isfinite(rho) else 0:.6f})')
    check(f'(4) rho = {rho}: X_box = 16 w_B - 4', abs(X[rho][0].real - (16 * wB - 4)) < 2e-3)
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
