"""Cross-check against the abelian J5 computation (E15; two codes: calc/trackJ5/threeloop.out, calc/refJ5/three.out).
With Papers I/II's one-loop gauge finite term (no transverse 5/6, L7_SW=1) and Paper II's kinetic finite counterterm
(471xi^2-92xi+1221)/43200, the C2 S2^2 part of the three-loop BMHV gluon T must be the abelian T2T4 photon:
  class D('b') = X3, D('s') = X2, G = X1 (poles of each class, raw, i.e. at L = 0),
  sum: local poles -(xi+9)(3xi-23)/(1620 ep^2) + (6317xi^2-2014xi-14653)/(291600 ep), L^1 = 22/3 - 16 z3/3, L^2 = -2/3,
  and with the RG (abelian: b2 = L^1 + b0 t20 - b0 xi d_xi t20, b0 = -2/3, t20 = two-loop constant) b2B[T2T4] = 197/324."""
import os, sys, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ep, xi, L, C2, CA, S2, z3 = sp.symbols('ep xi L C2 CA S2 z3')
OK = []


def check(label, c):
    OK.append(bool(c))
    print('  [%s] %s' % ('PASS' if c else 'FAIL', label))


def tot(tag, pred=lambda l: True):
    x = 0
    for lab, o, v in pickle.load(open(os.path.join(HERE, 'res3_%s.pkl' % tag), 'rb')):
        if pred(lab):
            x += v['PT']
    return sp.expand(x / sp.I)


def col(x, m):
    return sp.expand(sp.expand(x).coeff(C2, m[0]).coeff(CA, m[1]).coeff(S2, m[2]))


X3 = col(tot('GGB_D_sw', lambda l: "('b',)" in l), (1, 0, 2)).subs(L, 0)
X2 = col(tot('GGB_D_sw', lambda l: "('s',)" in l), (1, 0, 2)).subs(L, 0)
X1 = col(tot('GGB_G_sw'), (1, 0, 2)).subs(L, 0)
ref = {'X3': [-(3 * xi ** 2 + 4 * xi + 873) / sp.Integer(1620), (4727 * xi ** 2 - 4144 * xi + 1555200 * z3 - 2341483) / sp.Integer(291600)],
       'X2': [(3 * xi ** 2 + 4 * xi + 513) / sp.Integer(540), -(5257 * xi ** 2 - 3434 * xi + 518400 * z3 - 853073) / sp.Integer(97200)],
       'X1': [-(3 * xi ** 2 + 4 * xi + 153) / sp.Integer(540), (1929 * xi ** 2 - 908 * xi - 25821) / sp.Integer(32400)]}
for nm, x in (('X3', X3), ('X2', X2), ('X1', X1)):
    got = [sp.factor(x.coeff(ep, -2)), sp.factor(x.coeff(ep, -1))]
    print(nm, 'ep^-3:', x.coeff(ep, -3), ' poles:', got)
    check('%s poles = calc/refJ5/three.out (abelian T2T4, BMHV)' % nm,
          x.coeff(ep, -3) == 0 and all(sp.simplify(g - r) == 0 for g, r in zip(got, ref[nm])))
full = col(tot('GGB_D_sw') + tot('GGB_G_sw'), (1, 0, 2))
pl = sum(full.coeff(ep, -n) * ep ** -n for n in (1, 2, 3))
check('non-local poles cancel', sp.simplify(pl - pl.subs(L, 0)) == 0)
print('  local poles:', sp.collect(sp.expand(pl.subs(L, 0)), ep, sp.factor))
check('local poles = E15 T2T4 BMHV', sp.simplify(pl.subs(L, 0) - (-(xi + 9) * (3 * xi - 23) / (1620 * ep ** 2)
                                                                + (6317 * xi ** 2 - 2014 * xi - 14653) / (291600 * ep))) == 0)
fin = sp.expand(full.coeff(ep, 0))
lg = [sp.factor(fin.coeff(L, k)) for k in (1, 2, 3)]
print('  logs L^1, L^2, L^3:', lg)
check('logs = E15 (22/3 - 16 z3/3, -2/3, 0)', sp.simplify(lg[0] - (sp.Rational(22, 3) - 16 * z3 / 3)) == 0
      and lg[1] == sp.Rational(-2, 3) and lg[2] == 0)
# two-loop constant t20 (C2 S2 part, renormalized, SW set) from res3_GGB_L2_sw.pkl, then the abelian RG extraction
t2 = col(tot('GGB_L2_sw'), (1, 0, 1))
t20 = sp.expand(t2.coeff(ep, 0).subs(L, 0))
print('  two-loop t20[C2 S2] (SW set, longitudinal two-loop finite GG counterterm):', sp.factor(t20))
# Paper II puts the two-loop restoring counterterm in the form (1/2) Abar dbar^2 Abar (KS form), which also shifts the
# transverse coefficient by N_fin[C2 S2] = (17+5xi)/48 (E10); E15's t20 and b2 refer to that form.
t20 = sp.expand(t20 + (17 + 5 * xi) / sp.Integer(48))
check('t20 (KS form) = E5: 55/6 - 8 z3 + (199-61xi)/216',
      sp.simplify(t20 - (sp.Rational(55, 6) - 8 * z3 + (199 - 61 * xi) / sp.Integer(216))) == 0)
b0 = sp.Rational(-2, 3)
b2 = sp.expand(lg[0] + b0 * t20 - b0 * xi * sp.diff(t20, xi))
print('  b2B[T2T4] =', sp.factor(b2))
check('b2B[T2T4] = 197/324 (E15)', sp.simplify(b2 - sp.Rational(197, 324)) == 0)
print('%d checks, %d pass' % (len(OK), sum(OK)))
