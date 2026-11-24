# Referee J13c: assemble the two-loop non-singlet Z_5, Z_MS (Larin operator, n_f = 0), general xi.
import os, re, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); FW = os.path.join(HERE, 'fw')
ep, xi, z2, z3, z4, z5, D, a, CF, CA = sp.symbols('ep xi z2 z3 z4 z5 D a CF CA')
I = sp.I

def load(fn):
    txt = open(os.path.join(FW, fn)).read().split('* begin', 1)[1]
    txt = re.sub(r'\n\s+', '', txt)
    out = {}
    for line in txt.strip().split('\n'):
        if '=' not in line: continue
        n, v = line.split('=', 1)
        v = v.strip().rstrip(';').replace('^', '**')
        out[n.strip()] = sp.sympify(v, locals=dict(ep=ep, xi=xi, z2=z2, z3=z3, z4=z4, z5=z5, D=D))
    return out

G = load('gram.res')
GA = sp.Matrix([[G['GA11'], G['GA12']], [G['GA21'], G['GA22']]]).subs(D, 4 - 2*ep)
GV = sp.Matrix([[G['GV11'], G['GV12']], [G['GV21'], G['GV22']]]).subs(D, 4 - 2*ep)
assert sp.simplify(G['TA1'] - G['GA11']) == 0 and sp.simplify(G['TA2'] - G['GA21']) == 0

# prefactors: i^{n_qg} i^{n_q} (-i)^{n_g} i^{L} * extra * colour   (n_q without the insertion)
TOP = {'L1': (2, 1, 1, 1, 1, CF),
       'R': (4, 3, 2, 2, 1, CF**2),
       'X': (4, 3, 2, 2, 1, CF*(CF - CA/2)),
       'T': (3, 2, 3, 2, 1, -I/2*CA*CF),
       'G': (2, 1, 4, 2, sp.Rational(1, 2), CA*CF),
       'H': (2, 1, 2, 2, (-1)*(I**2)*1, -CA*CF)}
def pref(top, ins):
    nqg, nq, ng, L, ex, col = TOP[top]
    return I**nqg * I**(nq + ins) * (-I)**ng * I**L * ex * col

NORD = 3  # keep ep^-2..ep^2
def ser(x, n=NORD):
    return sp.expand(sp.series(sp.expand(x), ep, 0, n).removeO())

res = {}
for top in TOP:
    for op in ('SE', 'V', 'A'):
        r = load('%s_%s.res' % (top, op))
        ins = 0 if op == 'SE' else 1
        acc = {}
        for n, v in r.items():
            proj = n.split('Y')[1]
            acc[proj] = acc.get(proj, 0) + v
        for proj, v in acc.items():
            res[(top, proj)] = sp.expand(pref(top, ins) * v)

def coeffs(top):
    SV = sp.expand(I * res[(top, 'S')] / 4)
    F = GV.inv() * sp.Matrix([res[(top, 'V1')], res[(top, 'V2')]])
    t = GA.inv() * sp.Matrix([res[(top, 'A1')], res[(top, 'A2')]])
    return ser(SV), [ser(F[0]), ser(F[1])], [ser(t[0]), ser(t[1])]

C = {top: coeffs(top) for top in TOP}
print('== Ward identity per topology: F1 = -Sigma_V, F2 = -2 L ep F1 (L = loops)')
for top in TOP:
    SV, F, t = C[top]; L = TOP[top][3]
    w1 = ser(F[0] + SV, 2); w2 = ser(F[1] + 2*L*ep*F[0], 2)
    print('  %-2s' % top, 'F1+SigmaV ->', sp.simplify(w1), ' ; F2+2L ep F1 ->', sp.simplify(w2))

print('== one loop (bare, a units): F1 =', sp.factor(C['L1'][1][0].coeff(ep, -1)), '/ep + ...;  t1 pole', sp.factor(C['L1'][2][0].coeff(ep, -1)))

def two(k):  # sum of two-loop topologies for component k: ('F',0),('t',1) etc.
    return sum(C[top][k[0]][k[1]] if k[0] else C[top][0] for top in ('R', 'X', 'T', 'G', 'H'))

def renorm(one, two_):
    # a_B = a(1 - b0 a/ep), xi_B = xi - a CA (5/3 + xi/2)/ep (1 - xi)
    b0 = sp.Rational(11, 3)*CA
    dxi = -CA*(sp.Rational(5, 3) + xi/2)/ep*(1 - xi)
    return sp.expand(a*one + a**2*(two_ - b0/ep*one + dxi*sp.diff(one, xi)))

F1 = renorm(C['L1'][1][0], two((1, 0))); F2 = renorm(C['L1'][1][1], two((1, 1)))
t1 = renorm(C['L1'][2][0], two((2, 0))); t2 = renorm(C['L1'][2][1], two((2, 1)))
SV = renorm(C['L1'][0], two((0, 0)))

def trunc(x):
    x = sp.expand(x)
    return sum(x.coeff(a, k)*a**k for k in range(0, 3))

def poles(x):
    x = sp.expand(x); return sum(x.coeff(ep, -k)*ep**(-k) for k in (1, 2, 3))

# Z_2 from vector vertex finiteness, and from the self-energy
z = sp.symbols('z11 z21 z22')
Z2 = 1 + a*z[0]/ep + a**2*(z[1]/ep + z[2]/ep**2)
e = trunc(Z2*(1 + F1))
s1 = sp.solve([sp.expand(e).coeff(a, 1).coeff(ep, -1)], [z[0]]); e = e.subs(s1)
s2 = sp.solve([ser(e.coeff(a, 2)).coeff(ep, -1), ser(e.coeff(a, 2)).coeff(ep, -2)], [z[1], z[2]])
Z2 = sp.expand(Z2.subs(s1).subs(s2))
print('== Z_2 (from Z_2(1+F1) finite):', sp.collect(sp.expand(Z2 - 1), a))
chk = trunc(Z2*(1 - SV))
print('   Z_2(1-Sigma_V) poles:', [sp.simplify(poles(ser(chk.coeff(a, k)))) for k in (1, 2)])
chk = trunc(Z2*F2)
print('   Z_2 F2 poles:', [sp.simplify(poles(ser(chk.coeff(a, k)))) for k in (1, 2)])

m = sp.symbols('m11 m21 m22')
ZM = 1 + a*m[0]/ep + a**2*(m[1]/ep + m[2]/ep**2)
e = trunc(ZM*Z2*(1 + t1))
s1 = sp.solve([e.coeff(a, 1).coeff(ep, -1)], [m[0]]); e = trunc(e.subs(s1))
s2 = sp.solve([ser(e.coeff(a, 2)).coeff(ep, -1), ser(e.coeff(a, 2)).coeff(ep, -2)], [m[1], m[2]])
ZM = sp.expand(ZM.subs(s1).subs(s2))
print('== Z_MS^ns =', sp.collect(sp.factor_terms(sp.expand(ZM - 1)), a))
chk = trunc(ZM*Z2*t2)
print('   Z_MS Z_2 t2 poles:', [sp.simplify(poles(ser(chk.coeff(a, k)))) for k in (1, 2)])

f = sp.symbols('f1 f2')
Z5 = 1 + a*f[0] + a**2*f[1]
def fin(x, k): return ser(trunc(x).coeff(a, k)).coeff(ep, 0)
A1 = trunc(ZM*Z2*(1 + t1)); V1 = trunc(Z2*(1 + F1))
A2 = trunc(ZM*Z2*t2); V2 = trunc(Z2*F2)
sol1 = sp.solve([fin(Z5*A1, 1) - fin(V1, 1)], [f[0]])
sol2 = sp.solve([fin((Z5*A1).subs(sol1), 2) - fin(V1, 2)], [f[1]])
print('== projector 1: Z_5 = 1 +', sp.simplify(sol1[f[0]]), 'a +', sp.factor(sp.simplify(sol2[f[1]])), 'a^2')
print('   xi-dependence of Z_5^(2):', sp.simplify(sp.diff(sol2[f[1]], xi)), '; z2,z3:', sp.simplify(sp.diff(sol2[f[1]], z2)), sp.simplify(sp.diff(sol2[f[1]], z3)))
c1 = sp.simplify(fin(Z5*A2, 1) - fin(V2, 1))
c2 = sp.simplify(fin((Z5*A2).subs(sol1).subs(sol2), 2) - fin(V2, 2))
print('== projector 2 consistency with the same Z_5 (a^1, a^2 residues):', c1, ',', c2)
print('   Larin (n_f = 0): Z_5^ns = 1 - 4 CF a + (22 CF^2 - 107/9 CA CF) a^2 ; Z_MS^ns = 1 + 22/3 CA CF a^2/ep')
print('== bare two-loop pieces per topology (finite parts of t1 - F1, a^2 units, xi general):')
for top in ('R', 'X', 'T', 'G', 'H'):
    d = ser(C[top][2][0] - C[top][1][0])
    print('  %s: poles' % top, sp.factor(d.coeff(ep, -2)), '/ep^2 ,', sp.factor(d.coeff(ep, -1)), '/ep')
