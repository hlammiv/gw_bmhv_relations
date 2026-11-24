"""Track J6b: integrate the broken-phase building blocks of c3_massive.frm (massless fermions, massive R_xi bosons,
no IR regulator) exactly in D = 4 - 2 eps and compare BMHV - NDR with the common-IR-mass blocks of c1_vertex.out.
Integral normalisation as c1/b1:  int 1/(k^2+A)^2 = Gamma(eps) A^(-eps);  int 1/(k^2+A)^j = Gamma(j-D/2)/Gamma(j) A^(D/2-j);
angular average  <kbar^(2 n1) khat^(2 n2)> = (k^2)^(n1+n2) Poch(2,n1) Poch(nh/2,n2) / Poch(D/2,n1+n2).
Scaleless pieces (polynomials in k^2, pure 1/k^(2j)) vanish; IR convergence is asserted term by term.
"""
import sympy as sp

ep = sp.Symbol('ep')
nh = sp.Symbol('nh')
x = sp.Symbol('x')
D = 4 - 2 * ep
syms = sp.symbols('kb2 kh2 dF dB1 dL1 dB2 dL2')
kb2, kh2, dF, dB1, dL1, dB2, dL2 = syms
l1, r1, h1, l2, r2, h2, aL, aR, xb, xc = sp.symbols('l1 r1 h1 l2 r2 h2 aL aR xb xc')

def grab(fn, names):
    txt = open(fn).read()
    out = {}
    for nm in names:
        body = txt.split('   %s =' % nm)[1].split(';')[0]
        out[nm] = sp.expand(sp.sympify(body.replace('\n', ' ')))
    return out

names = ['sbL', 'sbR', 'sn', 'vbL', 'vbR', 'vn', 'tcL', 'tcR', 'tfL', 'tfR', 'tcN', 'tfN']
E = grab('c3_massive.out', names)
C1 = grab('c1_vertex.out', ['dSL', 'dSR', 'dVL', 'dVR', 'dTcL', 'dTcR', 'dTfL', 'dTfR'])

EG = sp.Symbol('gamma_E')
cache = {}
def integral(mon, m1, L1, m2, L2):
    """returns (rational prefactor in eps, pole residue P, finite part F) with int = pref*(P/eps + F + O(eps))"""
    n1, n2, a, b, c, d, e = mon
    key = (mon, m1, L1, m2, L2)
    if key in cache:
        return cache[key]
    s = n1 + n2
    assert s - a >= -1, ('IR divergent term', mon)
    ang = sp.rf(2, n1) * sp.rf(-ep, n2) / sp.rf(2 - ep, s)
    R = x**(s - a) / ((x + m1)**b * (x + L1)**c * (x + m2)**d * (x + L2)**e)
    P, Fv = 0, 0
    for t in sp.Add.make_args(sp.apart(sp.together(R), x)):
        num, den = sp.fraction(sp.factor(t))
        if not den.has(x):
            continue                                  # polynomial: scaleless
        pw = sp.Poly(den, x)
        roots = sp.roots(pw)
        assert len(roots) == 1 and not num.has(x), t
        (r0, j), = roots.items()
        A = -r0
        coef = num / pw.LC()
        if A == 0:
            continue                                  # 1/x^j: scaleless
        if j == 1:      # Gamma(-1+eps) A^(1-eps)
            P += -coef * A
            Fv += coef * A * (-1 + EG + sp.log(A))
        elif j == 2:    # Gamma(eps) A^(-eps)
            P += coef
            Fv += coef * (-EG - sp.log(A))
        else:
            Fv += coef * sp.gamma(j - 2) / sp.gamma(j) * A**(2 - j)
    cache[key] = (ang, sp.nsimplify(P), Fv)
    return cache[key]

def evaluate(expr, m1, L1, m2, L2, xbv, xcv):
    expr = sp.expand(expr.subs({xb: xbv, xc: xcv}))
    P = sp.Poly(expr, *syms)
    tot = 0
    for mon, coeff in P.terms():
        ang, Pi, Fi = integral(mon, m1, L1, m2, L2)
        pref = sp.series(ang * coeff.subs(nh, -2 * ep), ep, 0, 2).removeO()
        p0, p1 = pref.coeff(ep, 0), pref.coeff(ep, 1)
        tot += p0 * Pi / ep + p0 * Fi + p1 * Pi
    return sp.expand(tot)

points = [(sp.Integer(3), sp.Rational(2, 5), sp.Rational(7, 2), sp.Integer(3)),
          (sp.Integer(1), sp.Integer(1), sp.Integer(5), sp.Rational(1, 3)),
          (sp.Rational(9, 4), sp.Integer(2), sp.Rational(1, 7), sp.Integer(1))]
allok = True
for (m1, x1, m2, x2) in points:
    L1, L2 = x1 * m1, x2 * m2
    print('point: M_b^2 = %s, xi_b = %s, M_c^2 = %s, xi_c = %s' % (m1, x1, m2, x2))
    v = {nm: evaluate(E[nm], m1, L1, m2, L2, x1, x2) for nm in names}
    print('   NDR self-energy  sn =', v['sn'])
    print('   NDR vertex       vn =', v['vn'])
    print('   NDR conv triangle tcN =', v['tcN'])
    diffs = {'dSL': v['sbL'] - l2 * l1 * v['sn'], 'dSR': v['sbR'] - r2 * r1 * v['sn'],
             'dVL': v['vbL'] - l2 * aL * l1 * v['vn'], 'dVR': v['vbR'] - r2 * aR * r1 * v['vn'],
             'dTcL': v['tcL'] - l2 * l1 * v['tcN'], 'dTcR': v['tcR'] - r2 * r1 * v['tcN'],
             'dTfL': v['tfL'] - l2 * l1 * v['tfN'], 'dTfR': v['tfR'] - r2 * r1 * v['tfN']}
    for nm, dv in diffs.items():
        dv = sp.expand(sp.simplify(dv))
        ref = sp.expand(C1[nm].subs({xb: x1, xc: x2}))
        ok = sp.simplify(dv - ref) == 0
        allok &= ok
        print('   %-5s massive BMHV-NDR = common-IR-mass block: %s   (has eps pole or log: %s)'
              % (nm, ok, dv.has(ep) or dv.has(sp.log)))
print('all blocks mass independent:', allok)
assert allok
