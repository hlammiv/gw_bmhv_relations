"""Track L2: two-loop anomalous dimensions in BMHV (with its finite counterterms) and NDR, from the L-dependence of the
renormalised two-point functions (general xi), compared with the scheme-change formula built from the one-loop
conversion.  Conventions: a = g^2/16pi^2, mu da/dmu = -2 beta0 a^2 + ..., beta0 = 11/3 C_A - 2/3 S_2;
gamma_phi = (1/2) mu dln Z_phi/dmu (gamma_psi^(1) = xi C_2); mu dxi/dmu = -2 gamma_G xi;
RGE of a renormalised two-point function (1 + f):  [-2 d_L + beta_a d_a + beta_xi d_xi - 2 gamma](1 + f) = 0, L = ln(-p^2/mu^2).
Scheme change: if Gamma_B(phi; a, xi) = Gamma_N(Z^(1/2) phi; a(1+2 z_g), xi(1+z_xi)), Z = 1 + c(xi) a, z_g = c_g a,
z_xi = c_G a, then   gamma_B^(2) - gamma_N^(2) = 2 c_g gamma^(1) + c_G xi d_xi gamma^(1) - beta0 c + (1/2) b_xi xi d_xi c,
with b_xi = -2 gamma_G^(1)/a.  Run: python3 rg.py"""
import sympy as sp
import twoloop as T

sE, sL, X = T.sE, T.sL, T.XI
C2, CA, S2 = sp.symbols('C_2 C_A S_2')
R = sp.Rational


def fin(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if not t.has(sE)))


res = T.main()
beta0 = R(11, 3) * CA - R(2, 3) * S2
gG1 = -(R(13, 6) - X / 2) * CA + R(2, 3) * S2           # gamma_G^(1)
bxi = -2 * gG1
out = {}
for sc in ('N', 'B'):
    s1 = C2 * fin(res[sc, 'f'][0])
    s2 = C2 ** 2 * fin(res[sc, 'f'][1]) + C2 * S2 * fin(res[sc, 'f'][2]) + C2 * CA * fin(res[sc, 'f'][3])
    g1 = X * C2
    gpsi = sp.expand(-sp.diff(s2, sL) - beta0 * s1 + bxi / 2 * X * sp.diff(s1, X) - g1 * s1)
    # gluon: T1 = C_A T_YM + S_2 T_f ;  T2 (only the C_A S_2 part computed)
    TYM = fin(res[sc, 'ym'][0])
    Tf = fin(-sp.Rational(2, 3) * sL + (sp.Rational(10, 9) if sc == 'N' else sp.Rational(13, 9) + sp.Rational(1, 2)))
    T1 = CA * TYM + S2 * Tf
    T2 = CA * S2 * fin(res[sc, 'gl'][0])
    gG = sp.expand(-sp.diff(T2, sL) - beta0 * T1 + bxi / 2 * X * sp.diff(T1, X) - gG1 * T1)
    gGcas2 = sp.expand(gG.coeff(CA, 1).coeff(S2, 1))
    # ghost: gt1 = C_A g1, gt2 C_A S_2 part
    gt1 = CA * fin(res[sc, 'gh'][0])
    gt2 = CA * S2 * fin(res[sc, 'gh'][1])
    gc1 = sp.expand(-sp.diff(gt1, sL))
    gc = sp.expand(-sp.diff(gt2, sL) - beta0 * gt1 + bxi / 2 * X * sp.diff(gt1, X) - gc1 * gt1)
    gccas2 = sp.expand(gc.coeff(CA, 1).coeff(S2, 1))
    out[sc] = dict(psi=gpsi, G=gGcas2, c=gccas2)
    print('=== scheme', sc)
    for nm, v, cols in (('gamma_psi^(2)', gpsi, [(C2 ** 2, 'C_2^2'), (C2 * S2, 'C_2 S_2'), (C2 * CA, 'C_2 C_A')]),
                        ('gamma_G^(2)', gGcas2, [(1, 'C_A S_2')]), ('gamma_c^(2)', gccas2, [(1, 'C_A S_2')])):
        for c, lab in cols:
            cv = v if c == 1 else sp.Poly(sp.expand(v), C2, S2, CA).coeff_monomial(c)
            print('  %-14s %-8s = %-40s  (L-coefficient %s)' % (nm, lab, sp.factor(cv.subs(sL, 0)), sp.factor(sp.diff(cv, sL))))
# prediction
cG = R(5, 6) * S2
cg = -cG / 2
cpsi = C2 * (7 + 5 * X) / 6
pred_psi = sp.expand(2 * cg * X * C2 + cG * X * sp.diff(X * C2, X) - beta0 * cpsi + bxi / 2 * X * sp.diff(cpsi, X))
pred_G = sp.expand(2 * cg * gG1 + cG * X * sp.diff(gG1, X) - beta0 * cG).coeff(CA).coeff(S2)
gc1 = (X - 3) / 4 * CA
pred_c = sp.expand(2 * cg * gc1 + cG * X * sp.diff(gc1, X)).coeff(CA).coeff(S2)
print('=== B - N')
dpsi = sp.expand(out['B']['psi'] - out['N']['psi']).subs(sL, 0)
print('gamma_psi: computed', sp.collect(sp.expand(dpsi), [C2], sp.factor), '   predicted', sp.collect(pred_psi, [C2], sp.factor))
print('gamma_G [C_A S_2]: computed', sp.factor(sp.expand(out['B']['G'] - out['N']['G']).subs(sL, 0)), '   predicted', sp.factor(pred_G))
print('gamma_c [C_A S_2]: computed', sp.factor(sp.expand(out['B']['c'] - out['N']['c']).subs(sL, 0)), '   predicted', sp.factor(pred_c))
print('beta: two-loop coefficient unchanged (c_g xi-independent); not computed from Green functions here')
