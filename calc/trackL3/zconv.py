"""Track L3: two-loop conversion constants (exponential parametrisation) and the scheme-change formulas extended
to the next order.  Inputs are the finite local remainders printed by ghostsector.out, gluon.out, fvertex.out and
calc/trackL2/twoloop.out; they are re-read from those files and checked (string match) before use.

Conversion:  Gamma_B[phi, K; a, xi] = Gamma_N[phi', K'; a e^{2 z_g}, xi e^{z_xi}],  G' = e^{z_G/2} G, c' = e^{z_c/2} c,
psi' = e^{z_psi/2} psi, sources and cbar by the inverse of their partner (cbar like rho).  Then the tree coefficient of
each monomial is multiplied by exp(lin), lin as in trackL_vertices.tex Sec. 2:
  psibar psi: z_psi;  psibar G psi: z_psi + z_g + z_G/2;  GG(T): z_G;  cbar c: (z_c - z_G)/2;
  cbar G c, rho G c, zeta c c, Rbar c psi: z_g + z_c/2.
Remainder Delta_F (exponent level) at O(a^2) = (B - N - composition) - (1/2)(Delta_F^(1))^2.
Run: python -I zconv.py"""
import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
X = sp.Symbol('xi')
R = sp.Rational
CA, C2, S2 = sp.symbols('C_A C_2 S_2')


def need(fname, text):
    s = open(os.path.join(HERE, fname)).read().replace(' ', '')
    assert text.replace(' ', '') in s, 'not found in %s: %s' % (fname, text)


# ---------------------------------------------------------------- inputs (finite parts, units a^2 x colour)
need('gluon.out', 'gluon T remainder (B - N - z_xi xi d_xi T_YM): -(30*xi**2 - 337*xi - 747)/864')
need('gluon.out', 'N_B = -(67*xi + 73)/1080')
need('gluon.out', 'gluon C_2 S_2: T_B - T_N = -(167*xi - 245)/432')
need('gluon.out', 'N_B - N_N = (5*xi + 17)/48')
need('ghostsector.out', 'Delta_cbarc  = -(63*xi**2 - 1775)/3456')
need('ghostsector.out', 'Delta_cbarGc = -xi*(41*xi - 81)/1152')
need('ghostsector.out', 'Delta_zetacc = -5*xi**2/108')
need('fvertex.out', 'Delta_psiGpsi[C2S2] = -(552*xi**2 + 471*xi + 17977)/10800')
need('fvertex.out', 'Delta_psiGpsi[CAS2] = -(2019*xi**2 - 5363*xi + 28144)/86400')
need(os.path.join('..', 'trackL2', 'twoloop.out'), 'remainder = (879*xi**2 + 3212*xi - 3691)/2880')
need(os.path.join('..', 'trackL2', 'twoloop.out'), 'remainder = -(2679*xi**2 + 1792*xi + 55129)/43200')
need(os.path.join('..', 'trackL2', 'twoloop.out'), 'remainder = -(591*xi**2 - 12762*xi - 66229)/17280')

T_CAS2 = (747 + 337 * X - 30 * X ** 2) / R(864)
N_CAS2 = -(73 + 67 * X) / R(1080)
T_C2S2 = (245 - 167 * X) / R(432)
N_C2S2 = (17 + 5 * X) / R(48)
D_cc = (1775 - 63 * X ** 2) / R(3456)
D_cGc = X * (81 - 41 * X) / R(1152)
D_zcc = -5 * X ** 2 / R(108)
D_psiG = {'C2S2': -(552 * X ** 2 + 471 * X + 17977) / R(10800), 'CAS2': -(2019 * X ** 2 - 5363 * X + 28144) / R(86400)}
zpsi1 = (7 + 5 * X) / R(6)                                        # units a C_2
D_psi_lin = {'C2C2': (879 * X ** 2 + 3212 * X - 3691) / R(2880), 'C2S2': -(2679 * X ** 2 + 1792 * X + 55129) / R(43200),
             'C2CA': (66229 + 12762 * X - 591 * X ** 2) / R(17280), 'CAS2': 0}
D_psi = dict(D_psi_lin)
D_psi['C2C2'] = sp.expand(D_psi_lin['C2C2'] - zpsi1 ** 2 / 2)     # exponent level

f = sp.factor
print('==== two-loop conversion constants, exponential parametrisation, units a^2')
print('BMHV: BM one-loop counterterms (P_R kinetic term), MS-bar two-loop poles, and the non-symmetric two-loop finite')
print('counterterms needed by the Slavnov-Taylor identity:')
kappa = sp.factor(sp.expand(D_cGc - D_zcc))
print('  zeta s c :  +kappa a^2 C_A S_2 int zeta s c,  kappa =', kappa, ' (xi=1:', kappa.subs(X, 1), '; 2504.06080, 2610.38618: 35/432)')
K = {'C2S2': f(sp.expand(D_psi_lin['C2S2'] - D_psiG['C2S2'])),
     'CAS2': f(sp.expand(0 - D_psiG['CAS2'] + (D_cGc - D_cc)))}
print('  fermion  :  -K a^2 psibar i dbar P_R psi,  K[C_2S_2] =', K['C2S2'], ' (xi=1:', K['C2S2'].subs(X, 1), '; KS/L 41/108)')
print('                                          K[C_AS_2] =', K['CAS2'], ' (xi=1:', K['CAS2'].subs(X, 1), '; KS/L -25/144)')
print('  gluon    :  longitudinal  -N_fin (pbar pbar) with N_fin[C_AS_2] =', f(N_CAS2), ', N_fin[C_2S_2] =', f(N_C2S2))
print('              choice "long": purely longitudinal (Gbar dbar dbar Gbar);  choice "KS": Gbar box Gbar (adds N_fin to T)')
out = {}
for ch in ('long', 'KS'):
    zG = {'CAS2': sp.expand(T_CAS2 + (N_CAS2 if ch == 'KS' else 0)), 'C2S2': sp.expand(T_C2S2 + (N_C2S2 if ch == 'KS' else 0)),
          'S2S2': -R(25, 72)}                          # S_2^2: (1/2) z_G^(1)^2 artefact of the exponential form
    zc = {'CAS2': sp.expand(zG['CAS2'] + 2 * D_cc), 'C2S2': zG['C2S2'], 'S2S2': zG['S2S2']}
    zg = {'CAS2': sp.expand(D_cGc - D_cc - zG['CAS2'] / 2), 'C2S2': -zG['C2S2'] / 2, 'S2S2': -zG['S2S2'] / 2}
    out[ch] = (zG, zc, zg)
    print('---- choice', ch)
    for c in ('CAS2', 'C2S2', 'S2S2'):
        print('  [%s]  z_G = z_xi = %-34s z_c = %-34s z_g = %s' % (c, f(zG[c]), f(zc[c]), f(zg[c])))
    print('  d z_g / d xi :  C_AS_2', f(sp.diff(zg['CAS2'], X)), ';  C_2S_2', f(sp.diff(zg['C2S2'], X)))
print('---- z_psi^(2) (does not depend on the gluon choice)')
print('  fermion non-symmetric counterterm on the vertex (none on psibar psi):  z_psi = Delta_psibarpsi')
for c in ('C2C2', 'C2S2', 'C2CA', 'CAS2'):
    print('     [%s] %s' % (c, f(D_psi[c])))
print('  KS form (on psibar psi, -K):  z_psi = Delta_psibarpsi - K  ->  [C2S2]', f(sp.expand(D_psi['C2S2'] - K['C2S2'])),
      ' [CAS2]', f(sp.expand(-K['CAS2'])), ' (C_2^2, C_2C_A, C_A^2 need the C_2^2, C_2C_A, C_A^2 vertex: not computed)')
print('  zeta-form vs rho-form of the ghost counterterm: z_g + z_G/2 = Delta_cGc - Delta_cc is the same for both;')
print('  rho-form (-kappa rho~ s G) shifts z_c - z_G by -2 kappa:', f(sp.expand(2 * D_cc - 2 * kappa)))
print('  Landau gauge: Delta_cGc(0) =', D_cGc.subs(X, 0), ', kappa(0) =', kappa.subs(X, 0), '(antighost equation / Taylor)')
print('  z_g + z_G/2 =', f(sp.expand(D_cGc - D_cc)), ' (C_A S_2, choice independent)')

# ---------------------------------------------------------------- scheme change at the next order
a, xi = sp.symbols('a xi')
b0, b1, b2N, c1, g1, g2 = sp.symbols('b0 b1 b2N c1 gG1 gG2')
c2 = sp.Function('c2')(xi)
b2B = sp.Symbol('b2B')
bB = -2 * a ** 2 * (b0 + b1 * a + b2B * a ** 2)
bxi = -2 * (g1 * a + g2 * a ** 2) * xi
aN = a * sp.exp(2 * (c1 * a + c2 * a ** 2))
lhs = sp.expand(sp.series(sp.diff(aN, a) * bB + sp.diff(aN, xi) * bxi, a, 0, 5).removeO())
aNs = sp.expand(sp.series(aN, a, 0, 5).removeO())
rhs = sp.expand(sp.series(-2 * aNs ** 2 * (b0 + b1 * aNs + b2N * aNs ** 2), a, 0, 5).removeO())
sol = sp.solve(sp.Eq(lhs.coeff(a, 4), rhs.coeff(a, 4)), b2B)[0]
assert sp.expand(lhs.coeff(a, 3) - rhs.coeff(a, 3)) == 0      # two-loop beta unchanged (c1 xi-independent)
print('==== three-loop beta (mu da/dmu = -2 a^2 (b0 + b1 a + b2 a^2)):')
print('  b2_B - b2_N =', sp.expand(sol - b2N))
B0 = R(11, 3) * CA - R(2, 3) * S2
B1 = R(34, 3) * CA ** 2 - R(10, 3) * CA * S2 - 2 * C2 * S2
G1 = -(R(13, 6) - X / 2) * CA + R(2, 3) * S2
for ch in ('long', 'KS'):
    zg = out[ch][2]
    C2f = zg['CAS2'] * CA * S2 + zg['C2S2'] * C2 * S2 + zg['S2S2'] * S2 ** 2
    val = sp.expand((sol - b2N).subs(sp.Derivative(c2, xi), sp.diff(C2f, X)).subs({c2: C2f}).subs(
        {b0: B0, b1: B1, c1: -R(5, 12) * S2, g1: G1, xi: X}))
    print('  choice %s: b2_B - b2_N =' % ch, sp.collect(val, [CA, C2, S2], f))
    print('        xi-dependent part:', sp.collect(sp.expand(val - val.subs(X, 0)), [CA, C2, S2], f))
print('==== anomalous dimensions, all orders: gamma_B(a, xi) = gamma_N(a e^{2 z_g}, xi e^{z_xi}) + (1/2)(beta_a d_a + beta_xi d_xi) z')
g1s, g2s, g3s = sp.Function('gam1')(xi), sp.Function('gam2')(xi), sp.Function('gam3')(xi)
z1, z2 = sp.Function('z1')(xi), sp.Function('z2')(xi)
d1, d2 = sp.Function('d1')(xi), sp.Function('d2')(xi)
aN2 = a * sp.exp(2 * (c1 * a + c2 * a ** 2))
xN = xi * sp.exp(d1 * a + d2 * a ** 2)
gN = lambda A_, XI: (g1s.subs(xi, XI) * A_ + g2s.subs(xi, XI) * A_ ** 2 + g3s.subs(xi, XI) * A_ ** 3)
zz = z1 * a + z2 * a ** 2
bB3 = -2 * a ** 2 * (b0 + b1 * a)
bxi3 = -2 * (g1 * a + g2 * a ** 2) * xi
gam = sp.series(gN(aN2, xN) + (bB3 * sp.diff(zz, a) + bxi3 * sp.diff(zz, xi)) / 2, a, 0, 4).removeO()
g3diff = sp.expand(sp.expand(gam).coeff(a, 3) - g3s)
print('  gamma^(3)_B - gamma^(3)_N =', sp.collect(g3diff, [sp.Derivative(g1s, xi), sp.Derivative(g2s, xi)]))
print('  (d1, d2: z_xi = z_G; c1, c2: z_g; z1, z2: the field constant; gG1, gG2: gamma_G^(1,2) of the B scheme)')
