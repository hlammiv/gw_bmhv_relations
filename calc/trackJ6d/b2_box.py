"""Track J6d, step 2: the W-gamma and W-Z boxes of beta and muon decay, BMHV minus NDR.

Input: b1_box.txt (FORM, b1_box.frm): projected box integrands, terms coeff * kb2^n1 kh2^n2 dk^a dW dWx^. dN dNx^.,
for the four diagrams D13, D23, D14, D24, BMHV (B..) and NDR (N..), projections LL, LR, RL, RR onto
gammabar^lam P_X (x) gammabar_lam P_Y.

Radial integration in D = 4 + nh dimensions (exact):
   int (kbar^2)^n1 (khat^2)^n2 F(k^2) = c(n1, n2) int (k^2)^(n1+n2) F(k^2),
   c(n1, n2) = (n1+1)! (nh/2)_n2 / (2 + nh/2)_(n1+n2).
Every remaining scalar integral is checked UV and IR finite by power counting (photon mass lambda as common IR
regulator).  The scheme difference is then the nh -> 0 limit of [coeff_BMHV(nh) - coeff_NDR(nh)] times a finite
integral; the script checks that this coefficient vanishes at nh = 0 for every integral, diagram and projection.
Units: amplitude ratio to tree (-i g_W^2 / M_W^2) gammabar P_L (x) gammabar P_L, times 16 pi^2:
   ratio * 16 pi^2 = - M_W^2 * sum coeff * Jhat,   Jhat = int_0^oo dx x F(-x)   (Minkowski int d^4k/(2pi)^4 = i/(16pi^2) Jhat).
"""
import re
import sympy as sp

nh = sp.Symbol('nh')
xW, xN = sp.symbols('xW xN')
dk, dW, dWx, dN, dNx, kb2, kh2 = sp.symbols('dk dW dWx dN dNx kb2 kh2')
tags = sp.symbols('l1 r1 h1 l2 r2 h2 l3 r3 h3 l4 r4 h4')
l1, r1, h1, l2, r2, h2, l3, r3, h3, l4, r4, h4 = tags

# ------------------------------------------------------------------ read FORM output
txt = open('b1_box.txt').read().replace('\n', ' ')
E = {}
for m in re.finditer(r'(\w+)\s*=\s*([^;]*);', txt):
    E[m.group(1)] = sp.expand(sp.sympify(m.group(2).replace('^', '**')))
diags = ['13', '23', '14', '24']
projs = ['LL', 'LR', 'RL', 'RR']
assert len(E) == 32, len(E)

def poch(x, n):
    r = sp.Integer(1)
    for i in range(n):
        r *= (x + i)
    return r

def cfac(n1, n2):
    return sp.factorial(n1 + 1) * poch(nh / 2, n2) / poch(2 + nh / 2, n1 + n2)

def reduce_radial(expr):
    """-> {(n, a, eW, eWx, eN, eNx): coefficient(nh, tags, xi)}"""
    out = {}
    P = sp.Poly(expr, dk, dW, dWx, dN, dNx, kb2, kh2)
    for (a, eW, eWx, eN, eNx, n1, n2), c in P.terms():
        if c == 0:
            continue
        key = (n1 + n2, a, eW, eWx, eN, eNx)
        out[key] = sp.expand(out.get(key, 0) + c * cfac(n1, n2))
    return out

def finite(key):
    n, a, eW, eWx, eN, eNx = key
    p = 1 + n - a                     # power of x in  x * F(-x)
    nm = eW + eWx + eN + eNx          # massive denominators (all masses nonzero)
    return p >= 0 and p - nm <= -2, p, nm

print('=== (1) radial reduction, finiteness and BMHV - NDR at D -> 4, per diagram and projection ===')
R = {}
allfinite = True
for d in diags:
    for P in projs:
        RB = reduce_radial(E['B%s%s' % (d, P)])
        RN = reduce_radial(E['N%s%s' % (d, P)])
        R[('B', d, P)], R[('N', d, P)] = RB, RN
        keys = set(RB) | set(RN)
        bad = []
        for k in keys:
            ok, p, nm = finite(k)
            allfinite &= ok
            if not ok:
                bad.append(k)
            cB, cN = RB.get(k, 0), RN.get(k, 0)
            for c in (cB, cN):   # regular at nh = 0 (no 1/nh)
                assert sp.simplify(sp.denom(sp.together(c)).subs(nh, 0)) != 0
            diff0 = sp.simplify((cB - cN).subs(nh, 0))
            if diff0 != 0:
                bad.append(('diff', k, diff0))
        nB = sum(1 for k in RB if RB[k] != 0)
        print('  D%s %s: %2d integrals (BMHV %2d), all UV/IR finite: %s ; [BMHV - NDR](nh = 0) = 0 for each: %s'
              % (d, P, len(keys), nB, all(finite(k)[0] for k in keys), not any(isinstance(b, tuple) and b[0] == 'diff' for b in bad)))
        assert not bad, bad
print('  => every box integral is UV and IR finite; BMHV - NDR = O(nh) x finite = 0 at D = 4, for general')
print('     T_L, T_R, That on all four external fermions and general xi_W, xi_N.')

# structure of the O(nh) terms: which pieces carry hats
hatpieces = set()
for d in diags:
    for P in projs:
        for k, c in R[('B', d, P)].items():
            c0 = sp.expand(c.subs(nh, 0))
            for t in (h1, h2, h3, h4, r1, r2, r3, r4):
                if c0.has(t):
                    hatpieces.add((d, P, str(t)))
print('  BMHV coefficients at nh = 0 that contain h_f or r_f (should be none for LL, none at all):', sorted(hatpieces) or 'none')
nonLL = [(d, P) for d in diags for P in ('LR', 'RL', 'RR')
         if any(sp.simplify(c.subs(nh, 0)) != 0 for c in R[('B', d, P)].values())
         or any(sp.simplify(c.subs(nh, 0)) != 0 for c in R[('N', d, P)].values())]
print('  non-LL projections nonzero at nh = 0:', nonLL or 'none')

# ------------------------------------------------------------------ D = 4 values of the NDR box
MW2, MN2, lam2 = sp.symbols('M_W2 M_N2 lambda2', positive=True)
def Jhat(key, mN2, xw, xn):
    n, a, eW, eWx, eN, eNx = key
    p = 1 + n - a
    sgn = (-1) ** (n - a + eW + eWx + eN + eNx)
    ms = [MW2] * eW + [xw * MW2] * eWx + [mN2] * eN + [xn * mN2] * eNx
    assert len(set(ms)) == len(ms), 'repeated mass: evaluate at distinct parameters'
    # int_0^oo x^p / prod (x + m_j) dx = - sum_j (-m_j)^p log(m_j) / prod_{i != j} (m_i - m_j)
    val = 0
    for j, mj in enumerate(ms):
        den = 1
        for i, mi in enumerate(ms):
            if i != j:
                den *= (mi - mj)
        val += -(-mj) ** p * sp.log(mj) / den
    return sgn * val

def ndr_value(fermions, mN2, xw, xn, proj='LL', scheme='N'):
    """ratio*16pi^2 of the full box (sum of the four diagrams) for the given couplings."""
    tot = 0
    for d in diags:
        for k, c in R[(scheme, d, proj)].items():
            c = c.subs(nh, 0).subs(fermions).subs({xW: xw, xN: xn})
            if c == 0:
                continue
            tot += c * Jhat(k, mN2, xw, xn)
    return sp.expand(-MW2 * tot)

g, sw, cgam, cz = sp.symbols('g s_W c_gamma c_Z', positive=True)
cw = sp.sqrt(1 - sw**2)
e = g * sw
Qf = {'u': sp.Rational(2, 3), 'd': -sp.Rational(1, 3), 'nu': 0, 'e': -1}
T3f = {'u': sp.Rational(1, 2), 'd': -sp.Rational(1, 2), 'nu': sp.Rational(1, 2), 'e': -sp.Rational(1, 2)}
def coup(boson, f):
    Q, T3 = Qf[f], T3f[f]
    if boson == 'A':
        return e * Q, e * Q, cgam * e * Q
    return (g / cw) * (T3 - sw**2 * Q), -(g / cw) * sw**2 * Q, -cz * e * (sw / cw) * Q
procs = {'beta': ['u', 'd', 'e', 'nu'], 'mu': ['nu', 'e', 'e', 'nu']}   # f1 f2 | f3 f4 ; muon decay: (nu_mu bar mu)(e bar nu_e)
def tagsub(boson, proc):
    s = {}
    for i, f in enumerate(procs[proc]):
        L, Rr, H = coup(boson, f)
        s[tags[3 * i]], s[tags[3 * i + 1]], s[tags[3 * i + 2]] = L, Rr, H
    return s

print('\n=== (2) NDR boxes at D = 4 (the BMHV boxes are equal to these, see (1)) ===')
print('  Feynman gauge (xi_W = xi_N = 1), photon mass lambda -> 0, L = log(M_W^2/lambda^2); units alpha/(4 pi) = e^2/(16 pi^2):')
Lsym = sp.Symbol('L')
feyn = {}
for proc in ('beta', 'mu'):
    v = ndr_value(tagsub('A', proc), lam2, 1, 1)
    v = sp.limit(sp.expand(v.subs(sp.log(lam2), sp.log(MW2) - Lsym)), lam2, 0)
    feyn[proc] = sp.simplify(v / e**2)
    print('    W-gamma box, %-4s: %s' % (proc, feyn[proc]))
print('    beta - mu: %s   (= (alpha/pi) log(M_W/lambda): the quark-level short-distance log of Sirlin, Rev. Mod. Phys. 50 (1978) 573)'
      % sp.simplify(feyn['beta'] - feyn['mu']))
assert sp.simplify(feyn['beta'] - 3 * Lsym) == 0 and sp.simplify(feyn['mu'] - Lsym) == 0
MZ2 = sp.Symbol('M_Z2', positive=True)
for proc in ('beta', 'mu'):
    v = sp.simplify(ndr_value(tagsub('Z', proc), MZ2, 1, 1))
    print('    W-Z box, %-4s (units 1/16pi^2): %s' % (proc, sp.factor(v)))
vz = sp.simplify(ndr_value(tagsub('Z', 'beta'), MZ2, 1, 1) - ndr_value(tagsub('Z', 'mu'), MZ2, 1, 1))
print('    W-Z box, beta - mu: %s' % sp.factor(vz))
cw2 = sp.Symbol('c_W2', positive=True)
vzc = sp.simplify(vz.subs({MZ2: MW2 / cw2}).subs(sw, sp.sqrt(1 - cw2)) / (g**2 * (1 - cw2)))
print('      with M_W^2 = c_W^2 M_Z^2, in units e^2/16pi^2: %s  = 2 log(M_Z^2/M_W^2)' % sp.simplify(vzc))
assert sp.simplify(vzc - 2 * sp.log(1 / cw2)) == 0
print('    gamma + Z boxes, beta - mu = 2 log(M_W^2/lambda^2) + 2 log(M_Z^2/M_W^2) = 2 log(M_Z^2/lambda^2), i.e. (alpha/pi) log(M_Z/lambda):')
print('    the familiar log(M_Z/...) of the short-distance enhancement (Sirlin 1982; Marciano-Sirlin 1986), as a check of the setup')

print('\n  general gauge parameters, numerical check of the gauge-parameter dependence (NDR):')
import random
random.seed(7)
pt = {g: sp.Rational(65, 100), sw: sp.Rational(48, 100), MW2: sp.Rational(1), MZ2: sp.Rational(13, 10)}
for boson, mN2 in (('A', sp.Rational(1, 10**4)), ('Z', MZ2)):
    for (xw, xn) in ((sp.Rational(3, 7), sp.Rational(5, 3)), (sp.Rational(9, 4), sp.Rational(2, 9))):
        vals = {}
        for proc in ('beta', 'mu'):
            a = ndr_value(tagsub(boson, proc), mN2, xw, xn).subs(pt)
            b = ndr_value(tagsub(boson, proc), mN2, xw, sp.Rational(1, 3)).subs(pt)   # vary xi_N only
            c = ndr_value(tagsub(boson, proc), mN2, sp.Rational(1, 5), xn).subs(pt)   # vary xi_W only
            vals[proc] = (sp.N(a, 15), sp.N(a - b, 15), sp.N(a - c, 15))
        print('    %s, xi_W = %s, xi_N = %s: beta %.10f mu %.10f | xi_N-dependent part beta - mu: %.1e | xi_W-dependent part beta - mu: %.1e'
              % (boson, xw, xn, vals['beta'][0], vals['mu'][0], vals['beta'][1] - vals['mu'][1], vals['beta'][2] - vals['mu'][2]))
        assert abs(vals['beta'][1] - vals['mu'][1]) < 1e-12 and abs(vals['beta'][2] - vals['mu'][2]) < 1e-12
print('  the xi_N (longitudinal photon / Z) and the xi_W (longitudinal W) parts of the box are the same for beta and')
print('  muon decay (Ward identity: the longitudinal k-slash cancels the adjacent propagator, leaving tree-like terms')
print('  proportional to differences of the neutral couplings across a W vertex, (Q_1 - Q_2), (Q_3 - Q_4), resp. the')
print('  Z analogues, which are equal for the two processes); so the box part of the NDR beta/mu ratio is gauge independent.')

print('\n=== (3) BMHV at D = 4 with the evanescent couplings of S0-S3 / generic c: equal to NDR ===')
for boson, mN2 in (('A', lam2), ('Z', MZ2)):
    for proc in ('beta', 'mu'):
        sub = tagsub(boson, proc)
        dif = 0
        for d in diags:
            for P in projs:
                for k in set(R[('B', d, P)]) | set(R[('N', d, P)]):
                    cB = R[('B', d, P)].get(k, 0)
                    cN = R[('N', d, P)].get(k, 0)
                    dif += sp.simplify((cB - cN).subs(sub).subs(nh, 0))
        print('  %s box, %-4s, all projections, generic (c_gamma, c_Z), general xi: BMHV - NDR = %s' % (boson, proc, sp.simplify(dif)))
        assert sp.simplify(dif) == 0
print('  (couplings: photon T_L = T_R = eQ, That = c_gamma e Q;  Z: T_L = g/c_W (T3 - s_W^2 Q), T_R = -g/c_W s_W^2 Q,')
print('   That = -c_Z e t_W Q;  W: That^W = 0, as in calc/trackJ6b/c2_assemble.py)')

print('\n=== (4) O(nh) remainder (evanescent; vanishes at D = 4), Feynman gauge, sum of diagrams, LL ===')
for d in diags:
    tot = 0
    for k in set(R[('B', d, 'LL')]) | set(R[('N', d, 'LL')]):
        if k[3] or k[5]:
            continue
        dc = sp.factor(sp.series(R[('B', d, 'LL')].get(k, 0) - R[('N', d, 'LL')].get(k, 0), nh, 0, 2).removeO())
        if dc != 0:
            print('  D%s %s: %s' % (d, k, dc))

print('\n=== (5) cross-check against E18 (LEFT side): the hard region with dimensional IR regularization ===')
print('  massless photon, IR regulated dimensionally (D = 4 - 2 eps, nh = -2 eps): the box is IR divergent and the')
print('  O(nh) coefficients of (1)/(4) meet 1/eps_IR, giving a finite BMHV - NDR.  In pure DR the LEFT matrix element is')
print('  scaleless, so C^HV - C^NDR = (hard BMHV - hard NDR); E18: C^HV - C^NDR = -Delta r (alpha/4pi), per photon class.')
print('  Projection conventions of b1 (b3_proj.out): HV tau = 1 (Track K), NDR a = -3/4 (Cirigliano et al. family; the')
print('  uncrossed structure 16 + 3 nh is the same member, checked in b3_proj.out).  Feynman gauge xi_W = xi_A = 1.')
epsil = sp.Symbol('epsilon')
def Tdim(s, a, M2):
    Dd = 4 - 2 * epsil
    return (-1) ** (s + a) * sp.gamma(s + Dd / 2) * sp.gamma(a - s - Dd / 2) / (sp.gamma(Dd / 2) * sp.gamma(a)) * M2 ** (s + Dd / 2 - a)
def hard(scheme, d, sub):
    tot = 0
    for k, c in R[(scheme, d, 'LL')].items():
        n, a, eW, eWx, eN, eNx = k
        if eWx or eNx:
            continue                         # Feynman gauge
        assert eW == 1 and eN == 1
        c = c.subs(sub).subs(nh, -2 * epsil)
        tot += c * Tdim(n - a - 1, 1, MW2)   # photon 1/k^2 combined with the fermion 1/k^2's
    return -MW2 * tot
tau_, a_ = 1, -sp.Rational(3, 4)
E18 = {'13': -(-2 * a_ + sp.Rational(tau_, 2) - 3), '23': -(-2 * a_ + sp.Rational(tau_, 2) - 1)}
for cgv in (1, 0):
    for d, (fa, fb) in (('13', ('u', 'e')), ('23', ('d', 'e'))):
        sub = {l1: Qf['u'], r1: Qf['u'], h1: cgv * Qf['u'], l2: Qf['d'], r2: Qf['d'], h2: cgv * Qf['d'],
               l3: Qf['e'], r3: Qf['e'], h3: cgv * Qf['e'], l4: 0, r4: 0, h4: 0}
        hb = sp.series(sp.simplify(hard('B', d, sub)), epsil, 0, 1).removeO()
        hn = sp.series(sp.simplify(hard('N', d, sub)), epsil, 0, 1).removeO()
        dif = sp.nsimplify(sp.simplify(sp.expand(hb - hn)), rational=True)
        ch = Qf[fa] * Qf[fb]
        polesame = sp.simplify(sp.expand(hb).coeff(epsil, -1) - sp.expand(hn).coeff(epsil, -1)) == 0
        extra = ''
        if cgv == 1:
            extra = ' ; E18 (-Delta r class, tau = 1, a = -3/4): %s -> %s' % (E18[d], 'agrees' if sp.simplify(dif / ch - E18[d]) == 0 else 'DIFFERS')
        print('  c_gamma = %d, D%s (photon %s-%s): IR poles equal: %s ; (hard BMHV - hard NDR)/(Q_%s Q_%s) = %s%s'
              % (cgv, d, fa, fb, polesame, fa, fb, sp.simplify(dif / ch), extra))
        if cgv == 1:
            assert sp.simplify(dif / ch - E18[d]) == 0
print('  c_gamma = 1 (S2, S3: D-dimensional photon coupling, as in the LEFT of E18) reproduces the photon-box classes of')
print('  E18 from the SM side (one convention point tau = 1, a = -3/4).')
print('\n  (5b) summed hard box, beta and mu decay (all four diagrams, photon, Feynman gauge, units alpha/4pi):')
procs = {'beta': (Qf['u'], Qf['d'], Qf['e'], 0), 'mu': (0, -1, -1, 0)}   # (f1, f2, f3, f4): (u, d, e, nu_e), (nu_mu, mu, e, nu_e)
cg = sp.Symbol('c_gamma')
for cgv in (1, 0):
    tots = {}
    for pr, (q1, q2, q3, q4) in procs.items():
        sub = {l1: q1, r1: q1, h1: cgv * q1, l2: q2, r2: q2, h2: cgv * q2,
               l3: q3, r3: q3, h3: cgv * q3, l4: q4, r4: q4, h4: cgv * q4}
        t = 0
        for d in diags:
            hb = sp.series(sp.simplify(hard('B', d, sub)), epsil, 0, 1).removeO()
            hn = sp.series(sp.simplify(hard('N', d, sub)), epsil, 0, 1).removeO()
            t += sp.nsimplify(sp.simplify(sp.expand(hb - hn)), rational=True)
        tots[pr] = sp.simplify(t)
        assert sp.simplify(tots[pr] - sp.Rational(cgv ** 2 - 3, 2)) == 0
    print('  c_gamma = %d: hard BMHV - NDR, beta: %s, mu: %s, (c_gamma^2 - 3)/2 = %s; beta - mu = %s'
          % (cgv, tots['beta'], tots['mu'], sp.Rational(cgv ** 2 - 3, 2), sp.simplify(tots['beta'] - tots['mu'])))
print('  => the c_gamma dependence of the hard box is universal ((Q1 - Q2)(Q3 - Q4) = -1 for both processes) and cancels')
print('  in the beta/mu ratio; it matters only for the class-by-class comparison with E18 and for C_beta, C_mu separately.')
print('  [C] Away from (tau, a) = (1, -3/4), assuming hard(class) = -Delta r_class(tau, a) per diagram (checked only at this')
print('  point) and assigning mu-e to class c2: B_beta - B_mu (hard) = 4(X - 2)/3 with X = tau/2 - 2a; zero only at X = 2.')
tS, aS = sp.symbols('tau a')
rb, rc2 = -(-2 * aS + tS / 2 - 3), -(-2 * aS + tS / 2 - 1)
dBm = sp.expand(rb * Qf['u'] * Qf['e'] + rc2 * Qf['d'] * Qf['e'] - rc2 * 1)
print('  inferred hard B_beta - B_mu =', sp.factor(dBm), '; at (1, -3/4):', dBm.subs({tS: 1, aS: -sp.Rational(3, 4)}))
print('  With a photon mass (sections (1)-(3)) the SM box is c_gamma and (tau, a) independent.')
