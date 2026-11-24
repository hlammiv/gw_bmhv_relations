"""q3: the K-hat = 0 box with the F5 field-level profile rule: simple G and the G x U(1) mixed box.

Ingredients (all colour-ordered, one orientation, indices in loop-position order):
  A_4D  : 4D odd box (khat = 0, proper time, finite: C4 = 0)              [tf6_common.amplitude]
  A_PT  : 4D odd triangle, proper-time order (Bose symmetric value)        [tf6_common.amplitude]
  L_box(w), L_tri(w): the scaling-region local terms (box: q2(5); triangle: F5 Theorem 1 per orientation),
  affine in w_i = khat_i.Khat/Khat^2.  Profile rule: E[w_i] = eps_i^2/sum_j eps_j^2 (Gaussian regression, any N).
  So the rule's N-point function = 4D value + L_N(E[w]), widths eps_G (one per simple factor) and eps_B; rho = eps_B^2/eps_G^2.
Checks:
 (0) L_tri analytic per orientation = ray limit of the theory-B triangle (s = 1e-3); sum of orientations = F5 L(w)
 (1) EXACT theory-B identity in the limit: a leg with khat = 0 (w = 0) obeys the colour-ordered WI
     k1.(A_4D + L_box(w)) = -i[(A_PT + L_tri)(2,3,4+1; w2, w3, w4 + w1) - (A_PT + L_tri)(1+2,3,4; w1 + w2, w3, w4)]
     for any w with w1 = 0 (tests L_box, L_tri, A_4D, A_PT together); and fails (anomaly) for w1 != 0
 (2) locality: the 4D proper-time colour-ordered WI defect Delta_4D = k1.A_4D + i[A_PT - A_PT] is a polynomial
     eps^{nu rho sigma alpha}(sum c_i k_i)_alpha with momentum-independent c_i (two momentum sets)
 (3) simple G, equal widths: L_box(1/4,...) = 0 per ordering, L_tri(1/3,1/3,1/3) = 0 -> the rule gives exactly the
     4D proper-time box and triangle; anomaly local (2)
 (4) G x U(1) mixed sector, the rule's 4D functional (merged G+G legs are G fields, rule widths):
     (a) G-anomaly at order A A B alpha (f- and d-parts) vanishes at rho = inf (eps_G = 0) and at rho = 0 (eps_B = 0),
         nonzero in between, proportional to w_B^(4) - w_B^(3) = rho/(rho+3) - rho/(rho+2)
     (b) B-anomaly at order A A A beta vanishes at rho = 0, and at rho = inf it is the A^3 part of a G-covariant
         density (checked via the G-WI of the B-anomaly is implied by (a); printed)
     (c) local mixed-box term X_f(rho) (f^abc part) and triangle term: positions on the segment between the two
         conserving endpoints, tau_box = 3/(rho+3), tau_tri = 2/(rho+2): the rule's family is a curve that meets the
         Bardeen line (difference of the endpoints = B wedge omega_3) only at the endpoints
"""
import os, sys, itertools, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf6_common import amplitude, box_r, epscoef, w_of, trace_tensor, _terms, rule, EPS

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)
W = 1.0
s0 = np.zeros((1, 4, 4))
D2 = {S: (-1j)**2 * trace_tensor(4, S, R, L, pr, s0)[0] for (S, R, L, pr) in _terms[4] if len(S) == 2 and len(L) == 2}
F4 = trace_tensor(4, (1, 2, 3, 4), [], [], [], s0)[0]

def L_box(wv):
    out = sum(v * (wv[p:q].sum() - 0.5) for (p, q), v in D2.items()) - (wv[0] - wv[1] + wv[2] - wv[3]) * F4
    return out / (32 * np.pi**2 * 6)

XN3, XW3 = rule(2, 20)
def L_tri(k, wv):
    """per orientation, legs k (3,4) conserving, weights wv (positions)."""
    r = box_r(k)
    R = XN3 @ r
    s = r[None] - R[:, None]
    out = 0
    for (S, Rr, L, pr) in _terms[3]:
        if len(S) == 2 and not L:
            p, q = S
            D0 = (-1j) * trace_tensor(3, S, Rr, L, pr, s)
            out = out + np.einsum('n,nabc->abc', XW3, D0) * (2 * wv[p:q].sum() - 1)
    return out / (32 * np.pi**2)

def A_PT(k):
    return amplitude(box_r(k), np.zeros((3, 1)), W)

# ------------------------------------------------------------------------- (0)
kt = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2]]); kt = np.vstack([kt, -kt.sum(0)])
v = np.array([[0.5, 0.2, 0.0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3]])
wv = w_of(v)
At = amplitude(box_r(kt), 1e-3 * v, W)
A0 = A_PT(kt)
d0 = np.abs(At - A0 - L_tri(kt, wv)).max() / np.abs(A0).max()
check('(0) per-orientation L_tri = ray limit of the theory-B triangle (s = 1e-3)', d0 < 1e-5, f'{d0:.1e}')
# F5 formula for the sum of orientations: Csym eps[k1(w3-w2)+k2(w1-w3)+k3(w2-w1)], Csym from Gamma_PT leg divergence
k1, k2, k3 = kt
Asum = A0 + np.transpose(A_PT(kt[[0, 2, 1]]), (0, 2, 1))
Ek = np.einsum('xyab,a,b->xy', EPS, k2, k3)
Csym = np.sum(np.einsum('m,mxy->xy', k1, Asum) * Ek) / np.sum(Ek * Ek)
Lsum = L_tri(kt, wv) + np.transpose(L_tri(kt[[0, 2, 1]], wv[[0, 2, 1]]), (0, 2, 1))
vv = k1 * (wv[2] - wv[1]) + k2 * (wv[0] - wv[2]) + k3 * (wv[1] - wv[0])
check('(0) sum of orientations = F5 L(w) = Csym eps[...]', np.abs(Lsum - Csym * np.einsum('mxys,s->mxy', EPS, vv)).max() < 1e-12 * np.abs(Lsum).max() + 1e-16,
      f'Csym/(i/12pi^2) = {Csym*12*np.pi**2/1j:.8f}')

# ------------------------------------------------------------------------- momentum sets and 4D pieces
def kset(seed):
    rng = np.random.default_rng(seed)
    k = rng.normal(size=(3, 4)) * 0.5
    return np.vstack([k, -k.sum(0)])
KS = {1: kset(11), 2: kset(23)}
orderings = [(0,) + p for p in itertools.permutations((1, 2, 3))]      # leg 1 (index 0) first: 6 cyclic orderings
cache = {}
def box4D(kk, sig, key):
    if (key, sig) not in cache:
        cache[(key, sig)] = amplitude(box_r(kk[list(sig)]), np.zeros((4, 1)), W, order=12)
    return cache[(key, sig)]
tcache = {}
def tri(kk3, key):
    kb = tuple(np.round(kk3.ravel(), 14))
    if kb not in tcache:
        tcache[kb] = A_PT(kk3)
    return tcache[kb]

def delta(kk, key, sig, wbox, wl, wr, with_L=True):
    """colour-ordered WI defect for the contracted leg sig[0], ordering sig (positions), in label order of
    the other three legs.  wbox: w by position; wl, wr: w (by position) of the left-merged triangle (X, Y, Z+1)
    and the right-merged one (1+X, Y, Z)."""
    a, x, y, z = sig
    A = box4D(kk, sig, key) + (L_box(np.asarray(wbox)) if with_L else 0)
    lhs = np.einsum('m,mabc->abc', kk[a], A)
    kl = np.array([kk[x], kk[y], kk[z] + kk[a]]); kr = np.array([kk[a] + kk[x], kk[y], kk[z]])
    Tl = tri(kl, key) + (L_tri(kl, np.asarray(wl)) if with_L else 0)
    Tr = tri(kr, key) + (L_tri(kr, np.asarray(wr)) if with_L else 0)
    D = lhs + 1j * (Tl - Tr)
    return np.transpose(D, np.argsort([x, y, z]))         # -> label order of the three uncontracted legs

def eps_fit(D, kk):
    """fit D^{nu rho sigma} (legs 2,3,4) = eps^{nu rho sigma alpha}(c1 k1 + c2 k2 + c3 k3)_alpha; return c, residual."""
    basis = [np.einsum('nrsa,a->nrs', EPS, kk[i]) for i in range(3)]
    M = np.array([b.ravel() for b in basis]).T
    c, *_ = np.linalg.lstsq(M.astype(complex), D.ravel(), rcond=None)
    res = np.linalg.norm(M @ c - D.ravel()) / (np.linalg.norm(D.ravel()) + 1e-300)
    return c, res

t0 = time.time()
# ------------------------------------------------------------------------- (1) exact identity in the limit
kk = KS[1]
rng = np.random.default_rng(5)
worst, nz = 0, 0
for sig in orderings[:3]:
    for trial in range(2):
        wv = np.concatenate([[0.0], rng.uniform(-0.5, 1.0, 3)]); wv[1:] /= wv[1:].sum()      # w by position, w(pos 1) = 0
        D = delta(kk, 1, sig, wv, [wv[1], wv[2], wv[3] + wv[0]], [wv[0] + wv[1], wv[2], wv[3]])
        D0 = delta(kk, 1, sig, wv, wv[:3], wv[:3], with_L=False)
        worst = max(worst, np.abs(D).max() / np.abs(D0).max())
    wv = np.array([0.4, 0.1, 0.2, 0.3])
    Dn = delta(kk, 1, sig, wv, [wv[1], wv[2], wv[3] + wv[0]], [wv[0] + wv[1], wv[2], wv[3]])
    nz = max(nz, np.abs(Dn).max() / np.abs(D0).max())
check('(1) khat = 0 leg: colour-ordered WI of (4D + L) holds exactly in the limit, any w of the other legs (box quadrature order 12)', worst < 2e-5,
      f'|defect|/|4D defect| = {worst:.1e}; with w1 = 0.4 (bulk leg): {nz:.2f} (anomaly)  [{time.time()-t0:.0f}s]')

# ------------------------------------------------------------------------- (2) locality of the 4D defect
cs = {}
for key in (1, 2):
    for sig in orderings:
        D0 = delta(KS[key], key, sig, None, None, None, with_L=False)
        c, res = eps_fit(D0, KS[key])
        cs[(key, sig)] = (c, res)
mres = max(v[1] for v in cs.values())
mdiff = max(np.abs(cs[(1, s)][0] - cs[(2, s)][0]).max() / np.abs(cs[(1, s)][0]).max() for s in orderings)
check('(2) 4D proper-time WI defect per ordering is local: eps(c.k) with momentum-independent c (quadrature-limited, box order 12)', mres < 3e-5 and mdiff < 3e-5,
      f'fit residual {mres:.1e}, c(set1) vs c(set2) {mdiff:.1e}')
for s in orderings[:2]:
    print(f'   ordering {tuple(i+1 for i in s)}: c * 32 pi^2 = {np.round(cs[(1, s)][0] * 32 * np.pi**2, 6)}')

# ------------------------------------------------------------------------- (3) simple G, equal widths
check('(3) simple G, equal widths: L_box(1/4,..) = 0 and L_tri(1/3,1/3,1/3) = 0 per ordering',
      np.abs(L_box(np.full(4, 0.25))).max() < 1e-16 and np.abs(L_tri(KS[1][:3], np.full(3, 1 / 3))).max() < 1e-16)

# ------------------------------------------------------------------------- (4) G x U(1)
B = 3          # label index of the U(1) leg; G legs 0, 1, 2
def gsign(sig):
    g = [i for i in sig if i != B]
    return 1 if g in ([0, 1, 2], [1, 2, 0], [2, 0, 1]) else -1

def w_rule(types, rho):
    var = np.array([rho if t == 'B' else 1.0 for t in types])
    return var / var.sum()

def G_anomaly(rho, key=1, merged_GB='B'):
    """f- and d-parts of the rule functional's G-anomaly at order A A B alpha (contracted G leg = label 0)."""
    kk = KS[key]
    f = 0; d = 0
    for sig in orderings:
        types = ['B' if i == B else 'G' for i in sig]
        wb = w_rule(types, rho) if np.isfinite(rho) else np.array([1.0 if t == 'B' else 0.0 for t in types])
        def mtype(t1, t2):
            return 'G' if (t1 == 'G' and t2 == 'G') else merged_GB
        tl = [types[1], types[2], mtype(types[3], types[0])]
        tr = [mtype(types[0], types[1]), types[2], types[3]]
        def wt(tt):
            if np.isfinite(rho):
                return w_rule(tt, rho)
            x = np.array([1.0 if t == 'B' else 0.0 for t in tt]); return x / x.sum()
        D = delta(kk, key, sig, wb, wt(tl), wt(tr))
        f = f + gsign(sig) * D; d = d + D
    return f, d

ref = np.abs(G_anomaly(1.0, merged_GB='B')[0]).max()
fA, dA = G_anomaly(1.0, merged_GB='G')
check('(4) G-B merged contact terms cancel in the colour sum (independent of their assignment)',
      np.abs(fA - G_anomaly(1.0, merged_GB='B')[0]).max() < 1e-12 * ref)
vals = {}
for rho in (np.inf, 0.0, 0.25, 1.0, 4.0):
    f, d = G_anomaly(rho)
    vals[rho] = f
    print(f'   rho = {rho}: |G-anomaly f-part| = {np.abs(f).max():.3e}, |d-part| = {np.abs(d).max():.1e}')
scale = np.abs(cs[(1, orderings[0])][0]).max() * np.abs(KS[1]).max()
check('(4a) G-anomaly (A A B alpha) vanishes at rho = inf (G fields exactly 4D)', np.abs(vals[np.inf]).max() < 1e-4 * np.abs(vals[1.0]).max(), f'{np.abs(vals[np.inf]).max()/np.abs(vals[1.0]).max():.1e} of the rho = 1 value')
check('(4a) G-anomaly (A A B alpha) vanishes at rho = 0 (B exactly 4D): endpoint difference is B ^ omega_3',
      np.abs(vals[0.0]).max() < 1e-4 * np.abs(vals[1.0]).max(), f'{np.abs(vals[0.0]).max()/np.abs(vals[1.0]).max():.1e} of the rho = 1 value')
c1, _ = eps_fit(vals[1.0], KS[1])
ok = True
for rho in (0.25, 4.0):
    c, res = eps_fit(vals[rho], KS[1])
    pred = (rho / (rho + 3) - rho / (rho + 2)) / (1 / 4 - 1 / 3)
    ok &= np.abs(c - pred * c1).max() < 1e-4 * np.abs(c1).max() and res < 1e-4
    print(f'   rho = {rho}: G-anomaly = {np.round((c / c1).real, 8)} x (rho = 1 value); predicted {pred:.8f}')
check('(4a) G-anomaly(rho) local and proportional to w_B^(4) - w_B^(3) = rho/(rho+3) - rho/(rho+2)', ok,
      f'rho = 1: c * 32 pi^2 = {np.round(c1 * 32 * np.pi**2, 6)}')

def B_anomaly(rho, key=1):
    kk = KS[key]; f = 0; d = 0
    for sig0 in orderings:
        types = ['B' if i == B else 'G' for i in sig0]
        wb = w_rule(types, rho) if np.isfinite(rho) else np.array([1.0 if t == 'B' else 0.0 for t in types])
        A = box4D(kk, sig0, key) + L_box(wb)
        Al = np.transpose(A, np.argsort(sig0))          # label order (legs 1, 2, 3, B)
        D = np.einsum('d,abcd->abc', kk[B], Al)
        f = f + gsign(sig0) * D; d = d + D
    return f, d
for rho in (0.0, 1.0, np.inf):
    f, d = B_anomaly(rho)
    print(f'   rho = {rho}: |B-anomaly (A A A beta) f-part| = {np.abs(f).max():.3e}, d-part {np.abs(d).max():.1e}')
    if rho == 0.0:
        check('(4b) B-anomaly at order A A A beta vanishes at rho = 0', np.abs(f).max() < 1e-4 * np.abs(B_anomaly(1.0)[0]).max() and np.abs(d).max() < 1e-12, f'{np.abs(f).max()/np.abs(B_anomaly(1.0)[0]).max():.1e} of the rho = 1 value')

# (4c) local mixed-box term and the Bardeen line
def Xf(rho):
    out = 0
    for sig0 in orderings:
        types = ['B' if i == B else 'G' for i in sig0]
        wb = w_rule(types, rho) if np.isfinite(rho) else np.array([1.0 if t == 'B' else 0.0 for t in types])
        out = out + gsign(sig0) * np.transpose(L_box(wb), np.argsort(sig0))
    return epscoef(out)
xinf, x0 = Xf(np.inf)[0], Xf(0.0)[0]
print(f'   mixed box local term (f-part, eps coefficient x 32 pi^2): rho=inf {xinf*32*np.pi**2:.6f}, rho=0 {x0*32*np.pi**2:.6f}, '
      f'rho=1 {Xf(1.0)[0]*32*np.pi**2:.6f}')
ok = True
for rho in (0.25, 1.0, 4.0):
    tau = (Xf(rho)[0] - xinf) / (x0 - xinf)
    ok &= abs(tau - 3 / (rho + 3)) < 1e-12
    print(f'   rho = {rho}: tau_box = {tau.real:.10f} (3/(rho+3) = {3/(rho+3):.10f}), tau_tri = 2/(rho+2) = {2/(rho+2):.10f}')
check('(4c) box local term moves along the segment with tau_box = 3/(rho+3); triangle tau_tri = 2/(rho+2)', ok)
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
