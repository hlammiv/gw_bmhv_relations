"""Track J6: compare method A (Delta insertion, a1_delta.out) with method B' (regularized BMHV minus NDR
self-energy and zero-momentum vertex, b1_direct.out).
 (i)  kinetic counterterm, non-commuting words kept:  x_X^a = [kappa_X, T_X^a] with -kappa_X = dS_X + (1+2xi)/3 T_X T_X,
      i.e. the tag polynomial dS_X must equal (2+xi)/3 h2 h1 - (1-xi)/6 (h2 l1 + l2 h1) - (1+2xi)/3 l2 l1 ;
 (ii) vertex, commuting generators (internal boson commuting with the external direction, f = 0):
      y_X^a + dV_X^a + dS_X * a_X = 0 .
"""
import re
import sympy as sp

def grab(fn, names):
    txt = open(fn).read()
    out = {}
    for nm in names:
        body = txt.split('   %s =' % nm)[1].split(';')[0]
        out[nm] = body
    return out

l1, r1, h1, l2, r2, h2, aL, aR, w1, w2, w3, xi = sp.symbols('l1 r1 h1 l2 r2 h2 aL aR w1 w2 w3 xi')
A = grab('a1_delta.out', ['mL', 'mR'])
def qpart(body):
    parts = re.split(r'\+\s*([pq])\(rho\)\s*\*\s*\(', body)
    d = {}
    for k in range(1, len(parts), 2):
        d[parts[k]] = sp.expand(sp.sympify(parts[k + 1].rsplit(')', 1)[0].replace('\n', ' ')))
    return d
mL, mR = qpart(A['mL']), qpart(A['mR'])
B = {k: sp.expand(sp.sympify(v.replace('\n', ' '))) for k, v in grab('b1_direct.out', ['dSL', 'dSR', 'dVL', 'dVR']).items()}

print('(i) self-energy difference BMHV - NDR (coefficient of pslash P_X, units 1/16pi^2):')
for X, l_1, l_2 in (('L', l1, l2), ('R', r1, r2)):
    target = (2 + xi) / 3 * h2 * h1 - (1 - xi) / 6 * (h2 * l_1 + l_2 * h1) - (1 + 2 * xi) / 3 * l_2 * l_1
    print('   dS%s = %s' % (X, B['dS' + X]))
    print('   equals (2+xi)/3 That That - (1-xi)/6 {T,That} - (1+2xi)/3 T T :', sp.expand(B['dS' + X] - target) == 0)

# commuting specialisation of method A: generators are numbers; W_L = h(aL - aR), W_R = h(aR - aL), f-term absent
h, l, r = sp.symbols('h l r')
def commute(expr, X):
    # Delta3 = w1 (aL P_L + aR P_R) - w2 (aL P_R + aR P_L) + w3 : tags w1, w2 already carry their signs in the FORM output
    e = expr.subs({w3: 0})
    e = e.subs({w1: h, w2: h})
    e = e.subs({h1: h, h2: h, l1: l, l2: l, r1: r, r2: r})
    return sp.expand(e)
print('(ii) vertex identity in the commuting sector:')
for X, m in (('L', mL), ('R', mR)):
    y = commute(m['q'], X)
    x = commute(m['p'], X)
    dV = sp.expand(B['dV' + X].subs({h1: h, h2: h, l1: l, l2: l, r1: r, r2: r}))
    dS = sp.expand(B['dS' + X].subs({h1: h, h2: h, l1: l, l2: l, r1: r, r2: r}))
    a = aL if X == 'L' else aR
    print('   %s: y = %s' % (X, sp.factor(y)))
    print('      x (must vanish for commuting generators): %s ;  y + dV + dS*a = %s' % (x, sp.expand(y + dV + dS * a)))
    assert x == 0 and sp.expand(y + dV + dS * a) == 0
print('all checks passed')
