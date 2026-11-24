"""Referee J6d: analyse box_ref.py output.  Polynomial reconstruction in nh, D -> 4 comparison BMHV vs NDR,
NDR boxes (photon mass), O(nh) remainder, dimensional-IR hard region vs E18, gauge-parameter checks."""
import pickle, itertools
from fractions import Fraction
import sympy as sp
import mpmath as mp

NHS = [0, 2, 4, 6, 8]
CHECK = 10
data = {n: pickle.load(open(f'fw/box_nh{n}.pkl', 'rb')) for n in NHS}
try:
    data[CHECK] = pickle.load(open(f'fw/box_nh{CHECK}.pkl', 'rb')); have_check = True
except FileNotFoundError:
    have_check = False
nh = sp.Symbol('nh')

def rat(x):
    assert abs(x.imag) < 1e-8, x
    f = Fraction(x.real).limit_denominator(100000)
    assert abs(float(f) - x.real) < 1e-7, x
    return sp.Rational(f.numerator, f.denominator)

poly = {}
bad = 0
for key in data[0]:
    pts = [(n, rat(data[n][key])) for n in NHS]
    P = sp.expand(sp.interpolate(pts, nh))
    if have_check and sp.simplify(P.subs(nh, CHECK) - rat(data[CHECK][key])) != 0:
        bad += 1
    poly[key] = P
print('polynomials reconstructed from nh =', NHS, '; check point nh = %d available: %s, failures: %d'
      % (CHECK, have_check, bad))
maxdeg = max(sp.degree(P, nh) if P != 0 else 0 for P in poly.values())
print('max degree in nh:', maxdeg)

def cD(key):
    wl, nl = key[0], key[1]
    r = 1 + wl + nl
    D = 4 + nh
    den = 1
    for i in range(r):
        den *= (D + 2 * i)
    return sp.together(poly[key] / den)

COUP = {}
for f in range(1, 5):
    COUP[f] = sp.symbols(f'l{f} r{f} h{f}')
FI = {'D13': (1, 3), 'D23': (2, 3), 'D14': (1, 4), 'D24': (2, 4)}

def amp(wl, nl, d, sch, pr):
    i, j = FI[d]
    tot = 0
    for c1, a in zip('lrh', COUP[i]):
        for c2, b in zip('lrh', COUP[j]):
            k = (wl, nl, d, sch, pr, c1, c2)
            if k in poly:
                tot += a * b * cD(k)
    return sp.simplify(tot)

print('\n=== (1) D -> 4: BMHV - NDR per diagram, propagator piece, projection, general couplings ===')
allzero = True; nonLL = []; hr_left = []
for wl, nl in itertools.product((False, True), repeat=2):
    for d in FI:
        for pr in ('LL', 'LR', 'RL', 'RR'):
            B = amp(wl, nl, d, 'B', pr); N = amp(wl, nl, d, 'N', pr)
            diff0 = sp.simplify((B - N).subs(nh, 0))
            if diff0 != 0: allzero = False; print('  NONZERO', wl, nl, d, pr, diff0)
            B0 = sp.simplify(B.subs(nh, 0))
            if pr != 'LL' and (B0 != 0 or sp.simplify(N.subs(nh, 0)) != 0): nonLL.append((wl, nl, d, pr))
            if any(s in B0.free_symbols for s in sum([list(COUP[f][1:]) for f in COUP], [])): hr_left.append((wl, nl, d, pr))
print('  BMHV - NDR = 0 at nh = 0 for every (W piece, N piece, diagram, projection):', allzero)
print('  non-LL projections nonzero at nh = 0:', nonLL or 'none')
print('  BMHV(nh=0) depending on r_f or h_f:', hr_left or 'none')
print('  no 1/nh: coefficients are polynomials / [D(D+2)..], poles only at D = 0, -2, ...: True by construction')

print('\n=== (2) Feynman gauge, O(nh) remainder of the coefficient of the (k^2)^1 integral, LL ===')
slopes = {}
for d in FI:
    B = amp(False, False, d, 'B', 'LL'); N = amp(False, False, d, 'N', 'LL')
    s1 = sp.factor(sp.diff(B - N, nh).subs(nh, 0))
    slopes[d] = s1
    print('  %s: c_NDR(D=4) = %s ;  d/dnh (BMHV - NDR) at nh = 0 = %s' % (d, sp.factor(N.subs(nh, 0)), s1))
    print('        full BMHV - NDR(nh) =', sp.factor(B - N))

# physical couplings
Qd = {'u': sp.Rational(2, 3), 'd': -sp.Rational(1, 3), 'e': -1, 'nu': 0, 'mu': -1}
T3 = {'u': sp.Rational(1, 2), 'd': -sp.Rational(1, 2), 'e': -sp.Rational(1, 2), 'nu': sp.Rational(1, 2), 'mu': -sp.Rational(1, 2)}
PROC = {'beta': ('u', 'd', 'e', 'nu'), 'mu': ('nu', 'mu', 'e', 'nu')}
cg, e, g, sW, cW = sp.symbols('c_gamma e g s_W c_W', positive=True)

def subs_photon(expr, proc, c=cg):
    s = {}
    for f, name in zip(range(1, 5), PROC[proc]):
        l, r, h = COUP[f]
        s[l] = Qd[name]; s[r] = Qd[name]; s[h] = c * Qd[name]
    return expr.subs(s)

def subs_Z(expr, proc, hZ=None):
    s = {}
    for f, name in zip(range(1, 5), PROC[proc]):
        l, r, h = COUP[f]
        s[l] = g / cW * (T3[name] - sW**2 * Qd[name]); s[r] = -g / cW * sW**2 * Qd[name]
        s[h] = sp.Symbol('hZ_' + name)
    return expr.subs(s)

print('\n=== (3) NDR boxes, Feynman gauge, photon mass lambda -> 0, units alpha/4pi, L = ln(M_W^2/lambda^2) ===')
cF = {p: sum(subs_photon(amp(False, False, d, 'N', 'LL'), p) for d in FI).subs(nh, 0) for p in PROC}
for p in PROC: print('  gamma W box %s: %s * L' % (p, sp.simplify(cF[p])))
print('  beta - mu: %s * L' % sp.simplify(cF['beta'] - cF['mu']))
# Z: R = c/16pi^2 * M_W^2/(M_Z^2-M_W^2) ln(M_Z^2/M_W^2), M_W = c_W M_Z
cZ = {p: sp.simplify(sum(subs_Z(amp(False, False, d, 'N', 'LL'), p) for d in FI).subs(nh, 0)) for p in PROC}
fac = cW**2 / (1 - cW**2) * sp.log(1 / cW**2)
for p in PROC: print('  Z W box %s (units 1/16pi^2): %s' % (p, sp.factor(sp.simplify((cZ[p] * fac).subs(cW, sp.sqrt(1 - sW**2))))))
dZ = sp.simplify(((cZ['beta'] - cZ['mu']) * fac).subs(cW, sp.sqrt(1 - sW**2)) / (g**2 * sW**2))
print('  Z W box beta - mu in units e^2/16pi^2 = g^2 s_W^2/16pi^2:', sp.simplify(dZ), ' (= 2 ln(M_Z^2/M_W^2)?)',
      sp.simplify(dZ - 2 * sp.log(1 / (1 - sW**2))) == 0)
print('  photon-mass scheme: BMHV box = NDR box (section 1), for any c_gamma, hZ_f')

print('\n=== (4) BMHV - NDR with the physical couplings, all xi pieces, D = 4 ===')
for p in PROC:
    for wl, nl in itertools.product((False, True), repeat=2):
        ph = sum(subs_photon(amp(wl, nl, d, 'B', 'LL') - amp(wl, nl, d, 'N', 'LL'), p) for d in FI)
        zz = sum(subs_Z(amp(wl, nl, d, 'B', 'LL') - amp(wl, nl, d, 'N', 'LL'), p) for d in FI)
        print('  %s W-long %s N-long %s: photon %s, Z %s' % (p, wl, nl, sp.simplify(ph.subs(nh, 0)), sp.simplify(zz.subs(nh, 0))))

print('\n=== (5) dimensional IR (massless photon, Feynman gauge): hard BMHV - NDR = 2 * slope, units alpha/4pi ===')
print('    [R = -(e^2/16pi^2) c(D)/eps_IR + ..., nh = -2 eps  =>  R_B - R_N = 2 d/dnh (c_B - c_N)]')
for c in (1, 0):
    for p in PROC:
        tot = 0
        for d in FI:
            v = sp.simplify(2 * subs_photon(slopes[d], p, c))
            i, j = FI[d]
            qq = Qd[PROC[p][i - 1]] * Qd[PROC[p][j - 1]]
            if qq != 0:
                print('  c_gamma=%d %s %s (%s-%s): hard diff = %s = (%s) * Q Q' % (c, p, d, PROC[p][i - 1], PROC[p][j - 1], v, sp.simplify(v / qq)))
            tot += v
        print('  c_gamma=%d %s total hard box diff = %s' % (c, p, sp.simplify(tot)))

print('\n=== (6) general xi, NDR, numerical: gauge-parameter dependence beta vs mu (photon mass lambda^2 = 1e-2, M_W = 1) ===')
mp.mp.dps = 30
def Rnum(wl, nl, cval, MN2, xiW, xiN):
    r = 1 + wl + nl
    def F(K):
        k2 = -K
        v = cval * k2**r / (k2**2 * (k2 - 1) * (k2 - MN2))
        if nl: v *= -(1 - xiN) / (k2 - xiN * MN2)
        if wl: v *= -(1 - xiW) / (k2 - xiW)
        return v
    return -1 * mp.quad(lambda K: K * F(K), [0, MN2, 1, mp.inf])
for boson, MN2 in (('A', mp.mpf('1e-2')), ('Z', mp.mpf(1) / mp.mpf('0.77'))):
    for xiW, xiN in ((mp.mpf(3) / 7, mp.mpf(5) / 3), (mp.mpf(9) / 4, mp.mpf(2) / 9)):
        parts = {}
        for p in PROC:
            for wl, nl in itertools.product((False, True), repeat=2):
                expr = sum(amp(wl, nl, d, 'N', 'LL') for d in FI).subs(nh, 0)
                if boson == 'A':
                    cv = subs_photon(expr, p)
                else:
                    cv = subs_Z(expr, p).subs({g: 1, cW: sp.sqrt(sp.Rational(77, 100)), sW: sp.sqrt(sp.Rational(23, 100))})
                parts[(p, wl, nl)] = Rnum(wl, nl, float(sp.N(cv)), MN2, xiW, xiN)
        dW = (parts[('beta', True, False)] + parts[('beta', True, True)]) - (parts[('mu', True, False)] + parts[('mu', True, True)])
        dN = (parts[('beta', False, True)] + parts[('beta', True, True)]) - (parts[('mu', False, True)] + parts[('mu', True, True)])
        dWonly = parts[('beta', True, False)] - parts[('mu', True, False)]
        dNonly = parts[('beta', False, True)] - parts[('mu', False, True)]
        dWN = parts[('beta', True, True)] - parts[('mu', True, True)]
        print('  %s xi_W=%s xi_N=%s: beta-mu of [W-long only] %.2e, [N-long only] %.2e, [both long] %.2e'
              % (boson, mp.nstr(xiW, 4), mp.nstr(xiN, 4), float(dWonly), float(dNonly), float(dWN)))
