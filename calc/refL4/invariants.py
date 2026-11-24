"""refL4: which combination of K and B survives the ghost-sector freedom.
ST system after conversion (n_X = non-invariant finite CT coefficient on monomial X, units of its tree):
  psibar psi : D_pp + n_kin = z_psi            psibar G psi : D_pGp + n_V = z_psi + z_g + z_G/2
  Rbar c psi : D_R + n_R = z_g + z_c/2          zeta c c : D_z + n_z = z_g + z_c/2
  cbar G c   : D_cGc + n_rho = z_g + z_c/2      cbar c   : D_cc + n_cc = (z_c - z_G)/2
KS/L form: n_kin = -K, n_R = -B, n_V = 0."""
import sympy as sp
Dpp, DpGp, DR, Dz, DcGc, Dcc, nr, nz, ncc, K, B, zpsi, zg, zG, zc = sp.symbols('Dpp DpGp DR Dz DcGc Dcc n_rho n_z n_cc K B zpsi zg zG zc')
eqs = [Dpp - K - zpsi, DpGp - (zpsi + zg + zG/2), DR - B - (zg + zc/2), Dz + nz - (zg + zc/2), DcGc + nr - (zg + zc/2), Dcc + ncc - (zc - zG)/2]
sol = sp.solve(eqs, [K, B, zpsi, zg, zc, nz], dict=True)[0]
print("K     =", sol[K]); print("B     =", sol[B]); print("K + B =", sp.simplify(sol[K] + sol[B])); print("K - B =", sp.simplify(sol[K] - sol[B]))
xi = sp.Symbol('xi'); R = sp.Rational
Kv = {'CA^2': (73*xi**2 + 994*xi + 8853)/R(7680), 'C2CA': -(381*xi**2 + 9963*xi + 84136)/R(17280)}
Bv = {'CA^2': xi*(27 - 11*xi)/R(384), 'C2CA': xi*(33 - 17*xi)/R(576)}
for c in Kv:
    print(c, "K+B =", sp.factor(Kv[c] + Bv[c]), "  K-B =", sp.factor(Kv[c] - Bv[c]))
# C_A S_2 example: KS/L form vs rho-tilde form (n_z = 0, n_rho = n_cc = -kappa)
kap = xi*(37*xi + 243)/R(3456)
KL = dict(K=(519*xi**2 + 712*xi - 16231)/R(86400), B=-xi*(3*xi + 277)/R(3456))
rho = dict(K=KL['K'], B=17*xi*(xi - 1)/R(1728))
print("C_A S_2: KS/L form K-B =", sp.factor(KL['K'] - KL['B']), "; rho-form K-B =", sp.factor(rho['K'] - rho['B']), "; difference", sp.factor(KL['K'] - KL['B'] - rho['K'] + rho['B']), "= -kappa?", sp.simplify(KL['K'] - KL['B'] - rho['K'] + rho['B'] + kap) == 0)
