"""t1: control.  One-loop odd triangle of theory B at khat_e = 0 (bare Weyl zero mode), same FORM/proper-time
pipeline as the two-loop code.  The linearly divergent k = 1 (one Wick pair) term is defined by the proper-time
order of trackF_odd.tex (Feynman parameters before T): int dT/(2T) e^{-T Delta} -> -ln(Delta)/2 + const, and the
const multiplies a coefficient whose simplex integral must vanish (checked).  Expect the Bose-symmetric consistent
anomaly: k_i . Gamma = C eps(e_j, e_l, p_j, p_l) on every leg, |C| = 1/(12 pi^2), and a nonzero value at (p,-p,0).
"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import tf7_eval as EV
import gen_form as GF

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)


def tri(seq, p, ep, order=40):
    code = EV.compiled('tri', seq)
    P = {'e1': p[0], 'e2': p[1], 'e3': p[2]}
    r = []
    acc = np.zeros(4)
    for v in seq:
        acc = acc - P[v]
        r.append(acc.copy())
    r = np.array(r)
    X, WX = EV.rule(2, order)
    R = X @ r
    s = r[None] - R[:, None]
    Delta = X @ np.einsum('ij,ij->i', r, r) - np.einsum('pi,pi->p', R, R)
    V = {f's{i + 1}': s[:, i] for i in range(3)}
    for j in range(3):
        V[f'ep{j + 1}'] = np.broadcast_to(ep[j], (len(WX), 4))
    env = EV.make_env(V)
    val, cst = 0j, 0j
    for (mA, mB, kk), cc in code.items():
        coef = eval(cc, {}, env)
        if kk == 0:
            val += (WX * coef / Delta).sum()
        elif kk == 1:
            val += (WX * coef * (-0.5 * np.log(Delta))).sum()
            cst += (WX * coef).sum()
    return val / (16 * np.pi**2) / 2, cst


seqs = [('e1', 'e2', 'e3'), ('e1', 'e3', 'e2')]
rng = np.random.default_rng(3)
p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
ep = rng.normal(size=(3, 4))
C = 1 / (12 * np.pi**2)
for leg in range(3):
    E = ep.copy(); E[leg] = p[leg]
    v = 0j
    for s in seqs:
        a, c0 = tri(s, p, E)
        v += a
        check(f'const term integrates to 0 (leg {leg + 1}, {s})', abs(c0) < 1e-10, f'{abs(c0):.1e}')
    j, l = [m for m in range(3) if m != leg]
    ref = np.linalg.det(np.array([ep[j], ep[l], p[j], p[l]]))
    print(f'  leg {leg + 1}: k.Gamma = {v:.10f},  ratio to eps(e_j,e_l,p_j,p_l)/(12 pi^2) = {v / (C * ref):.8f}')
    check(f'leg {leg + 1}: |k.Gamma| = (1/12pi^2)|eps|', abs(abs(v) - C * abs(ref)) < 1e-7 * C * abs(ref) + 1e-12)
# value at (p,-p,0) along eps(e1,e2,e3,p)
pp = np.array([p1, -p1, np.zeros(4)])
v = sum(tri(s, pp + 1e-9 * 0, ep)[0] for s in seqs)
ref = np.linalg.det(np.array([ep[0], ep[1], ep[2], p1]))
print(f'  (p,-p,0): Gamma = {v:.10f} = {v / (C * ref):.8f} x eps(e1,e2,e3,p)/(12 pi^2)')
check('(p,-p,0) one-loop value nonzero (= the anomaly coefficient)', abs(v) > 0.5 * C * abs(ref))
print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
