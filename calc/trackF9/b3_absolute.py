"""b3 (Track F9): absolute check of Prop. B1.  The leading large-K tail of the two-loop fixed-K odd function is
predicted from the ONE-loop massless Weyl triangle alone:
     lim lam^4 Gamma^EE(K)/K^2 = cos^2(theta) * 8 * [ d/ds Gamma_tri(g_s p_i, g_s eps_i)/det(g_s) ]_{s=0},  g_s = 1 + s e e^T,
(the response of the triangle to the kinetic-tensor deformation delta + s e e; factor 8 = 2 photon orientations x 2
(from gamma_a (qslash+Kslash) gamma_a = -2(...)) x 2 (from the expansion of 1/(q+K)^2), see the note), and c_cc = (n/2) c_EE.
The triangle is taken from the Track F7 control (calc/trackF7/t1_triangle.py: same FORM/proper-time pipeline and
normalization as the two-loop code; Bose-symmetric proper-time prescription; the prediction does not depend on the
prescription).  Compared with the lam -> infinity extrapolation of the two-loop numbers along e_1..e_4:
theta = 0 EE from calc/refF9/r4_l16.out, r4_l32.out (c_inf = c_32 + (c_32 - c_16)/3, sign of this code), and this
code's theta = 45, 60 rows when present.
usage: python3 -I b3_absolute.py
"""
import os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'trackF7'))
import numpy as np
import tf7_eval as EV

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


def tri(seq, p, ep, order=40):
    code = EV.compiled('tri', seq)
    P = {'e1': p[0], 'e2': p[1], 'e3': p[2]}
    r, acc = [], np.zeros(4)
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
    val = 0j
    for (mA, mB, kk), cc in code.items():
        coef = eval(cc, {}, env)
        val += (WX * coef / Delta).sum() if kk == 0 else (WX * coef * (-0.5 * np.log(Delta))).sum()
    return val / (32 * np.pi ** 2)


def gam_tri(p, ep):
    return sum(tri(s, p, ep) for s in (('e1', 'e2', 'e3'), ('e1', 'e3', 'e2')))


p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
ep = np.random.default_rng(1).normal(size=(3, 4))


def response(e, h=1e-3):
    out = []
    for s in (h, -h):
        g = np.eye(4) + s * np.outer(e, e)
        out.append(gam_tri(p @ g, ep @ g) / np.linalg.det(g))
    return (out[0] - out[1]) / (2 * h)


pred = np.array([8 * response(d).imag for d in np.eye(4)])
print('prediction 8 dGamma_tri/ds along e_1..e_4: ' + ' '.join(f'{x:+.5e}' for x in pred) + f'   (sum = {pred.sum():+.1e})')
check('prediction is traceless (sum over the cross-polytope = 0)', abs(pred.sum()) < 1e-6 * np.abs(pred).max())


def ref9(lam):
    fn = os.path.join(HERE, '..', 'refF9', f'r4_l{lam}.out')
    return np.array([-float(re.search(r'sum=\S+?([+-]\d\.\d+e[+-]\d+)j', L).group(1)) for L in open(fn) if 'dir=' in L])


def mine(th, typ, lam):
    for fn in ('b1_th45.out', 'b1_th60.out', 'b1_th0_cc.out'):
        f = os.path.join(HERE, fn)
        if not os.path.exists(f):
            continue
        v = [float(re.search(r'sum=\S+?([+-]\d\.\d+e[+-]\d+)j', L).group(1)) for L in open(f)
             if L.startswith(f'lam={float(lam)} th={th} {typ} cp dir=')]
        if len(v) >= 4:
            return np.array(v[-4:])
    return None


c16, c32 = ref9(16), ref9(32)
cinf = c32 + (c32 - c16) / 3
print('theta=0 EE (refF9): lam=16: ' + ' '.join(f'{x:+.5e}' for x in c16) + '\n                    lam=32: ' + ' '.join(f'{x:+.5e}' for x in c32)
      + '\n               lam->inf: ' + ' '.join(f'{x:+.5e}' for x in cinf))
print('ratio two-loop (lam->inf) / prediction: ' + ' '.join(f'{x:.5f}' for x in cinf / pred))
check('theta=0 EE: two-loop tail = 8 x one-loop triangle response, each direction within 0.5%', np.abs(cinf / pred - 1).max() < 5e-3,
      f'max dev {np.abs(cinf / pred - 1).max():.1e}')
for th, c2 in (('45', 0.5), ('60', 0.25), ('0', 1.0)):
    for typ, f in (('EE', 1.0), ('cc', 0.5)):
        a, b = mine(th, typ, 8), mine(th, typ, 16)
        b32 = mine(th, typ, 32)
        if b is None or a is None:
            continue
        if b32 is not None:
            ext = b32 + (b32 - b) / 3; lab = '16,32'
        else:
            ext = b + (b - a) / 3; lab = '8,16'
        r = ext / (c2 * f * pred)
        print(f'theta={th} {typ}: lam->inf (from lam={lab}): ' + ' '.join(f'{x:+.5e}' for x in ext) + '   ratio to cos^2 f pred: ' + ' '.join(f'{x:.4f}' for x in r))
        check(f'theta={th} {typ}: tail = cos^2(theta) f_type x prediction within 3%', np.abs(r - 1).max() < 0.03, f'max dev {np.abs(r - 1).max():.1e}')
# 24-cell directions (off-diagonal components of Q): lam = 8 only, so agreement to a few per cent (lam^-2 corrections)
f = os.path.join(HERE, 'b1_th45_24cell.out')
H1 = 0.5 * np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]], float)
H2 = 0.5 * np.array([[-1, 1, 1, 1], [1, -1, 1, 1], [1, 1, -1, 1], [1, 1, 1, -1]], float)
if os.path.exists(f):
    for ds, Hm in (('h1', H1), ('h2', H2)):
        ph = np.array([8 * response(d).imag for d in Hm])
        for typ, ff in (('EE', 1.0), ('cc', 0.5)):
            v = [float(re.search(r'sum=\S+?([+-]\d\.\d+e[+-]\d+)j', L).group(1)) for L in open(f)
                 if L.startswith(f'lam=8.0 th=45 {typ} {ds} dir=')]
            if len(v) >= 4:
                v = np.array(v[:4]); pr = 0.5 * ff * ph
                dev = np.abs(v - pr).max() / np.abs(pr).max()
                print(f'24-cell {ds} {typ} lam=8: two-loop ' + ' '.join(f'{x:+.4e}' for x in v) + '\n' + ' ' * 20 + 'prediction ' + ' '.join(f'{x:+.4e}' for x in pr))
                check(f'24-cell {ds} {typ}: lam = 8 values within 6% (of the largest entry) of the leading-tail prediction', dev < 0.06, f'max dev {dev:.3f}')
# omega independence of the leading tail: w = 0.2 (w02_tail.out), theta = 45
f = os.path.join(HERE, 'w02_tail.out')
if os.path.exists(f):
    for typ, ff in (('EE', 1.0), ('cc', 0.5)):
        vals = {}
        for lam in (8, 16):
            v = [float(re.search(r'sum=\S+?([+-]\d\.\d+e[+-]\d+)j', L).group(1)) for L in open(f)
                 if L.startswith(f'lam={float(lam)} th=45 {typ} cp dir=')]
            if len(v) >= 4:
                vals[lam] = np.array(v[:4])
        if len(vals) == 2:
            ext = vals[16] + (vals[16] - vals[8]) / 3
            r = ext / (0.5 * ff * pred)
            print(f'w=0.2 theta=45 {typ}: lam->inf (from lam=8,16): ' + ' '.join(f'{x:+.5e}' for x in ext) + '   ratio to cos^2 f pred: ' + ' '.join(f'{x:.4f}' for x in r))
            check(f'w=0.2 theta=45 {typ}: same leading tail (omega-independent) within 3%', np.abs(r - 1).max() < 0.03, f'max dev {np.abs(r - 1).max():.1e}')
print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
