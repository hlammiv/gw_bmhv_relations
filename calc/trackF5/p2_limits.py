"""p2: the odd triangle of theory B with three bulk legs and its limits as all khat_i -> 0.

Conventions and normalization as calc/trackF4/o2 (Csym = i/12pi^2 per leg for the proper-time value Gamma_PT).
Checks:
 (1)  khat = 0: Gamma_PT Bose symmetric, |Csym| = 1/12pi^2 (reproduces trackF4 o2(5,6))
 (2)  one bulk leg: F(lam = 0.5) = 0.7186193 (trackF4 table)
 (3)  bulk Ward identity k_i.Gamma_i + khat_i.U_i = 0 on every leg, both orientations, three-bulk-leg configurations
      with Khat != 0 (oblique in 3 transverse directions; collinear n = 1)
 (4)  RAY LIMIT THEOREM: Gamma(s khat) -> Gamma_PT + L(w) as s -> 0, w_i = khat_i.Khat/Khat^2, leg anomalies 3 w_i Csym;
      L(w) = Csym eps^{mu nu rho sigma}[k1(w3-w2) + k2(w1-w3) + k3(w2-w1)]_sigma;  corrections O(s^2)
 (5)  analytic form: L = 1/(32pi^2) sum_orient int d^2x [-(1-2w2) D12 + (1-2w1) D13 - (1-2w3) D23] (chain positions)
 (6)  surjectivity: every w with sum 1 is a ray limit (n = 1, khat_i = w_i)
 (7)  Khat = 0, relative momenta delta != 0: Gamma -> Gamma_PT as delta -> 0 (O(s^2))
 (8)  near Khat = 0 at fixed delta: Gamma - Gamma_PT = L(w) with w ~ delta.Khat/Khat^2 unbounded (1/|Khat| singularity)
 (9)  uniform khat_i = q: Bose symmetric at finite q; limit = Gamma_PT, orientation by orientation (d and f colour parts)
 (10) omega independence of the limit (species-dependent omega)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tri5 import full, leg_divs, L_pred, w_pred, rule
from tf5_common import T4

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

ORD = 20
w = 1.0
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
Z = np.zeros((3, 1))
Gs, (Gsa, _), (Gsb, _) = full(k1, k2, k3, Z, w, ORD)
cs, res = leg_divs(Gs, k1, k2, k3)
Csym = cs[0]
check('(1) Gamma_PT Bose symmetric, |C| = 1/12pi^2', np.allclose(cs, Csym, rtol=1e-9) and res < 1e-10
      and abs(abs(Csym) * 12 * np.pi**2 - 1) < 1e-8, f'C/(i/12pi^2) = {np.round(cs*12*np.pi**2/1j, 10)}')
nrm = np.abs(Gs).max()

G1, _, _ = full(k1, k2, k3, np.array([[1.0], [0], [0]]), w, ORD)
F = leg_divs(G1, k1, k2, k3)[0][0] / (3 * Csym)
check('(2) one bulk leg, lam = 0.5: F = 0.7186193 (trackF4)', abs(F - 0.7186193) < 2e-7, f'F = {F.real:.8f}')

# (3) bulk Ward identities on all legs
def bulk_wi(kh, label):
    legs = [(k1, k2, k3, [0, 1, 2]), (k2, k3, k1, [1, 2, 0]), (k3, k1, k2, [2, 0, 1])]
    worst = 0
    for (a, b, c, perm) in legs:
        _, (Ga, Va), (Gb, Vb) = full(a, b, c, kh[perm], w, ORD, want_U=True)
        for Gx, Vx in ((Ga, Va), (Gb, Vb)):
            worst = max(worst, np.abs(np.einsum('m,mxy->xy', a, Gx) + Vx).max() / np.abs(Vx).max())
    check(f'(3) bulk WI on legs 1,2,3, both orientations, {label}', worst < 1e-9, f'max rel {worst:.1e}')
bulk_wi(np.array([[0.5, 0.2, 0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3]]), 'oblique khat (3 directions)')
bulk_wi(np.array([[0.7], [-0.2], [0.4]]), 'collinear khat (n = 1)')

# (4) ray limits
dirs = {'random A': np.array([[0.5, 0.2, 0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3]]),
        'random B': np.array([[-0.8, 0.1, 0.4], [0.2, 0.9, -0.3], [0.3, -0.2, 0.5]]),
        'one bulk leg': np.array([[1.0, 0, 0], [0, 0, 0], [0, 0, 0]]),
        'two equal legs (q,q,0)': np.array([[1.0, 0, 0], [1.0, 0, 0], [0, 0, 0]]),
        'antiparallel (q,-q/2,0)': np.array([[1.0, 0, 0], [-0.5, 0, 0], [0, 0, 0]]),
        'orthogonal (q e1, q e2, 0)': np.array([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 0]]),
        'uniform (q,q,q)': np.array([[0.3, 0.4, 0], [0.3, 0.4, 0], [0.3, 0.4, 0]])}
print('\nray limits: leg anomalies / Csym at s = 1e-2, 1e-3 vs 3 w_i')
for name, v in dirs.items():
    wv = w_pred(v)
    devs = []
    for s in (1e-2, 1e-3):
        G, _, _ = full(k1, k2, k3, s * v, w, ORD)
        c, _ = leg_divs(G, k1, k2, k3)
        devs.append(np.abs(G - Gs - L_pred(wv, k1, k2, k3, Csym)).max() / nrm)
    print(f'   {name:28s} w = {np.round(wv, 4)}  3w = {np.round(3*wv, 4)}  measured(1e-3) = {np.round((c/Csym).real, 5)}'
          f'  |G-G_PT-L|/|G_PT| = {devs[0]:.1e}, {devs[1]:.1e}')
    check(f'(4) ray limit {name}', devs[1] < 2e-5 and devs[1] < devs[0] / 30, f'ratio {devs[0]/devs[1]:.0f} per decade (s^2: 100)')

# (5) analytic form of L from the DD-pair integrals (no T integral)
XN, XW = rule(ORD)
def L_analytic(wv):
    out = np.zeros((4, 4, 4), complex)
    for (a, b, c, wc, tp) in ((k1, k2, k3, wv, False), (k1, k3, k2, wv[[0, 2, 1]], True)):
        r = np.array([-a, c, np.zeros(4)])
        R = XN @ r
        s_ = r[None] - R[:, None]
        D12 = (-1j) * np.einsum('mxyc,nc->nmxy', T4, s_[:, 2])
        D13 = (-1j) * np.einsum('mxby,nb->nmxy', T4, s_[:, 1])
        D23 = (-1j) * np.einsum('maxy,na->nmxy', T4, s_[:, 0])
        Lo = np.einsum('n,nmxy->mxy', XW, -(1 - 2 * wc[1]) * D12 + (1 - 2 * wc[0]) * D13 - (1 - 2 * wc[2]) * D23)
        out += np.transpose(Lo, (0, 2, 1)) if tp else Lo
    return out / (32 * np.pi**2)
worst = 0
for name, v in dirs.items():
    wv = w_pred(v)
    worst = max(worst, np.abs(L_analytic(wv) - L_pred(wv, k1, k2, k3, Csym)).max() / nrm)
check('(5) L(w) = DD-pair integrals with weights -(1-2w2), +(1-2w1), -(1-2w3)', worst < 1e-12, f'{worst:.1e}')

# (6) surjectivity (n = 1): khat_i = w_i gives Khat = 1 and w exactly
for wt in (np.array([-1.0, 0.5, 1.5]), np.array([2.0, 2.0, -3.0]), np.array([0.2, 0.3, 0.5])):
    G, _, _ = full(k1, k2, k3, 1e-3 * wt[:, None], w, ORD)
    c, _ = leg_divs(G, k1, k2, k3)
    check(f'(6) target w = {wt}: leg anomalies 3w', np.allclose((c / Csym).real, 3 * wt, atol=1e-4), f'{np.round((c/Csym).real, 5)}')

# (7) Khat = 0, delta != 0
v0 = np.array([[1.0, 0], [-0.5, 0.8], [-0.5, -0.8]])
prev = None
for s in (0.1, 0.03, 0.01):
    G, _, _ = full(k1, k2, k3, s * v0, w, ORD)
    d = np.abs(G - Gs).max() / nrm
    print(f'   Khat = 0, s = {s}: |G - G_PT|/|G_PT| = {d:.2e}, leg anomalies {np.round((leg_divs(G,k1,k2,k3)[0]/Csym).real, 5)}')
    prev = d
check('(7) Khat = 0, delta -> 0: Gamma -> Gamma_PT (O(s^2))', prev < 5e-5)

# (8) near Khat = 0 at fixed s: 1/|Khat| growth
s = 0.05
for eta in (1e-1, 1e-2, 1e-3):
    vv = v0.copy(); vv[0, 0] += eta
    G, _, _ = full(k1, k2, k3, s * vv, w, ORD)
    c, _ = leg_divs(G, k1, k2, k3)
    wv = w_pred(vv)
    rel = np.abs((c / Csym).real - 3 * wv).max() / np.abs(3 * wv).max()
    check(f'(8) eta = {eta}: leg anomalies = 3w = {np.round(3*wv, 2)} (|w| ~ 1/eta)', rel < 3e-3, f'measured {np.round((c/Csym).real, 2)}')

# (9) uniform q
q = np.array([[0.2, 0.3], [0.2, 0.3], [0.2, 0.3]])
Gq, _, _ = full(k1, k2, k3, q, w, ORD)
Gq2, _, _ = full(k2, k1, k3, q, w, ORD)
Gq3, _, _ = full(k1, k3, k2, q, w, ORD)
bose = max(np.abs(Gq - np.transpose(Gq2, (1, 0, 2))).max(), np.abs(Gq - np.transpose(Gq3, (0, 2, 1))).max()) / nrm
check('(9) uniform q = (0.2,0.3) finite: Bose symmetric', bose < 1e-10, f'{bose:.1e}; |G_q - G_PT|/|G_PT| = {np.abs(Gq-Gs).max()/nrm:.2e} (finite-q, nonlocal)')
for s in (1e-2, 1e-3):
    G, (Ga, _), (Gb, _) = full(k1, k2, k3, s * q / np.linalg.norm(q[0]), w, ORD)
    da = np.abs(Ga - Gsa).max() / nrm; db = np.abs(Gb - Gsb).max() / nrm; df = np.abs((Ga - Gsa) - (Gb - Gsb)).max() / nrm
    print(f'   uniform s = {s}: orientation a {da:.1e}, orientation b {db:.1e}, f-part (a - b) {df:.1e}')
check('(9) uniform limit = Gamma_PT for each orientation (d and f colour parts)', da < 5e-6 and db < 5e-6 and df < 1e-12)

# (10) omega independence
v = dirs['random A']
ws = []
for om in (0.4, 1.0, 2.5):
    G, _, _ = full(k1, k2, k3, 1e-3 * v, om, ORD)
    ws.append((leg_divs(G, k1, k2, k3)[0] / Csym).real)
check('(10) limit independent of omega (0.4, 1, 2.5)', np.abs(np.array(ws) - 3 * w_pred(v)).max() < 1e-4, f'{np.round(np.array(ws), 5).tolist()}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
