"""refJ4c r3: combine the FORM/Forcer results of r2_gen.py (own code) into x[C_F^2] (calibration against Paper II /
index B9) and x[C_F C_A] (the worker's new number), group by group.  The two-loop pieces scale as (p^2)^{-2eps},
the one-loop counterterm pieces as (p^2)^{-eps}; the log L = ln(p_E^2) is restored from that.
Usage: python3 -I r3_combine.py <depth>"""
import re, sys, os, sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
eps, xi, Lg = sp.symbols('eps xi L')
z2, z3, z4, cf, dl2, kap = sp.symbols('z2 z3 z4 cf dl2 kap')
depth = sys.argv[1] if len(sys.argv) > 1 else '4'

def load(fn):
    txt = open(os.path.join(HERE, 'fw', fn)).read()
    out = {}
    for name, body in re.findall(r'E(\w+)=\((.*?)\);', txt, re.S):
        b = body.replace('\n', '').replace(' ', '').replace('i_', 'I').replace('ep', 'eps')
        out[name] = sp.sympify(b, locals=dict(eps=eps, xi=xi, z2=z2, z3=z3, z4=z4, cf=cf, dl2=dl2, kap=kap, I=sp.I))
    return out

R = load('one_d%s.res' % depth)
for f in ('X', 'R', 'T', 'G'):
    fn = 'two%s_d%s.res' % (f, depth)
    if os.path.exists(os.path.join(HERE, 'fw', fn)):
        R.update(load(fn))

def ser(e, n=0):
    return sp.series(sp.expand(e), eps, 0, n + 1).removeO()
def pole(e):
    s = sp.expand(ser(e, 0))
    return sum(s.coeff(eps, -k) * eps**-k for k in (1, 2, 3))
def xy(name):
    p1, p2 = R[name + 'P1'], R[name + 'P2']
    return sp.expand((4 * p1 - p2) / 3), sp.expand(4 * (p2 - p1) / 3)
def withlog(e, loops):
    """multiply by (p^2)^{-loops eps} = exp(-loops eps L) and expand to eps^0"""
    return sp.expand(ser(sp.expand(e * sp.series(sp.exp(-loops * eps * Lg), eps, 0, 4).removeO()), 0))
def show(tag, e):
    e = sp.expand(e)
    parts = [(eps**-2, 'eps^-2'), (eps**-1, 'eps^-1')]
    s = []
    for k in (2, 1):
        c = sp.factor(e.coeff(eps, -k))
        if c != 0: s.append('(%s)/eps^%d' % (c, k))
    c0 = sp.expand(e.subs(eps, 0)) if all(e.coeff(eps, -k) == 0 for k in (1, 2)) else sp.expand(e - sum(e.coeff(eps, -k) * eps**-k for k in (1, 2)))
    c0 = c0.subs(eps, 0)
    for v in (Lg,):
        pass
    s.append('%s' % sp.collect(sp.expand(c0), [Lg, z2, z3], sp.factor))
    print('  %-46s %s' % (tag, '  +  '.join(s)))
    return e

print('== one loop (own Feynman rules) ==')
x1, y1 = xy('W1')
print('  x1 =', sp.factor(x1.subs(eps, 0)), ' y1 =', sp.factor(sp.expand(y1).subs(eps, 0)), '  [Paper I: (5+xi)/6, 0]')
cfv = sp.factor(x1.subs(eps, 0))
d2 = -pole(R['SIG'])
print('  delta_2 = -K[Sigma] =', sp.factor(d2), ' (x C_F)   [standard -xi/eps]')
vab = sp.expand((4 * R['VABP1'] - R['VABP2']) / 3); vna = sp.expand((4 * R['VNAP1'] - R['VNAP2']) / 3)
d1ab = -pole(vab); d1na = -pole(vna)
print('  delta_1: abelian graph', sp.factor(d1ab), 'x (C_F - C_A/2); non-abelian graph', sp.factor(d1na), 'x C_A')
print('  => delta_1 C_A part =', sp.factor(-d1ab / 2 + d1na), '  [standard -(3+xi)/(4eps)];  delta_1 C_F part = delta_2:',
      sp.simplify(d1ab - d2) == 0)
long_ = sp.expand(R['PIL'])
print('  gauge loop k.Pi.k (must vanish) =', sp.factor(ser(long_, 2)), '-> kap = 1')
PIG = sp.expand(R['PIG'].subs(kap, 1)); PIL = sp.expand(long_.subs(kap, 1))
print('  transversality at kap=1 through eps^3:', sp.expand(ser(PIL, 3)) == 0)
pi_amp = sp.expand(ser(-PIG / (3 - 2 * eps), 3))
cpi = -pole(pi_amp)
# fermion loop: Pi_f = a (k^2 gbar - kk) + b k^2 gbar, k^2 = -1: kk-contraction = b k^4 = b ; g-contraction = -3a - 4b
bF = R['PFL']; aF = sp.expand((-R['PFG'] - 4 * bF) / 3)
print('  pole ratio gauge/chiral-fermion transverse =', sp.factor(sp.expand(pole(pi_amp) / pole(aF))),
      '  [standard -(13-3xi)/4 (C_A/T)]; fermion-loop non-transverse b =', sp.factor(ser(bF, 0)), '(finite)')
print('  c_f = x1(eps=0) =', cfv)

def X(name):
    return xy(name)

out = {}
if 'W1P1' in R and 'X1P1' in R and 'T1P1' in R and 'G1P1' in R:
    print('\n== C_F C_A (direct, own integrand, Forcer) ==')
    x1e = x1
    # T groups: colour -(i/2) C_F C_A
    Tg = []
    for s in (1, 3):
        xt, yt = X('T%d' % s)
        two = sp.expand(-sp.I / 2 * xt); twoy = sp.expand(-sp.I / 2 * yt)
        ct = sp.expand(d1na * x1e); cty = sp.expand(d1na * y1)
        g = withlog(two, 2) + withlog(ct, 1); gy = withlog(twoy, 2) + withlog(cty, 1)
        show('T group, site %s: x' % ('p-k-l' if s == 1 else 'p-k'), g); show('            y', gy)
        Tg.append(g)
    xg, yg = X('G1')
    xg = sp.expand(xg.subs(kap, 1)); yg = sp.expand(yg.subs(kap, 1))
    xcg, ycg = X('CG')
    G = withlog(xg, 2) + withlog(sp.expand(cpi * xcg), 1); Gy = withlog(yg, 2) + withlog(sp.expand(cpi * ycg), 1)
    show('G group: x', G); show('         y', Gy)
    xX = sum(X('X%d' % s)[0] for s in (1, 3, 5)); yX = sum(X('X%d' % s)[1] for s in (1, 3, 5))
    Xc = withlog(sp.expand(-xX / 2), 2) + withlog(sp.expand(-d1ab * x1e), 1)
    Xcy = withlog(sp.expand(-yX / 2), 2) + withlog(sp.expand(-d1ab * y1), 1)
    show('crossed C_A part (-1/2 x abelian crossed): x', Xc); show('            y', Xcy)
    tot = sp.expand(sum(Tg) + G + Xc)
    show('TOTAL x[C_F C_A]', tot)
    w = -(3 * xi**2 + 9 * xi + 110) / (72 * eps) + (4913 + 369 * xi - 12 * xi**2) / 2160
    print('  worker value - mine =', sp.simplify(sp.expand(w - tot)))
    wT = -(1 + xi) * (5 + xi) / (16 * eps) + (209 - 76 * xi - 25 * xi**2) / 288
    wG = -5 * (13 - 3 * xi) / (72 * eps) + (45 * xi**2 + 219 * xi - 74) / 432
    wX = xi * (5 + xi) / (12 * eps) + (23 * xi**2 + 69 * xi + 358) / 360
    print('  per group worker - mine: T', [sp.simplify(wT - t) for t in Tg], ' G', sp.simplify(wG - G), ' crossed', sp.simplify(wX - Xc))
    print('  xi=1:', sp.nsimplify(tot.subs(xi, 1)))

if 'R1P1' in R and 'X1P1' in R:
    print('\n== C_F^2 calibration (rainbow + crossed + vertex ct + kinetic ct line incl. c_f) ==')
    two = sum(X('R%d' % s)[0] for s in (1, 3, 5)) + sum(X('X%d' % s)[0] for s in (1, 3, 5))
    twoy = sum(X('R%d' % s)[1] for s in (1, 3, 5)) + sum(X('X%d' % s)[1] for s in (1, 3, 5))
    xcl, ycl = X('CL')
    one = sp.expand(2 * d1ab * x1 + xcl.subs({dl2: d2, cf: cfv})); oney = sp.expand(2 * d1ab * y1 + ycl.subs({dl2: d2, cf: cfv}))
    tot = withlog(two, 2) + withlog(one, 1); toty = withlog(twoy, 2) + withlog(oney, 1)
    show('x[C_F^2]', tot); show('y[C_F^2]', toty)
    tgt = -xi * (17 + 3 * xi) / (24 * eps) - (3 * xi**2 + 519 * xi + 4558) / 1440
    print('  Paper II Y^4 - mine =', sp.simplify(tgt - tot))
