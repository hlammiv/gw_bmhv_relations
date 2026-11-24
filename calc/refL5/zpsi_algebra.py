"""refL5: claim 1/2 of trackL_gaps.tex re-derived from the conversion equations (not from either note's table).
Exponential conversion, monomials psibar psi (z_psi), psibar G psi (z_psi + s'), s' = z_g + z_G/2.
Non-invariant finite coefficients n_kin (on psibar i dbar-slash P_R psi), n_V (on psibar g Gbar-slash P_R psi):
   D_pp + n_kin = z_psi ,  D_pGp + n_V = z_psi + s'.
Ghost sector (L4 Sec. free): s' = (D_cGc + n_rho) - (D_cc + n_cc).  Inputs: Delta's and K from E10-E14 (two-code)."""
import sympy as sp
xi, z, nk, nv, s, Dpp, DpGp, sig = sp.symbols('xi z n_kin n_V sprime Dpp DpGp sigma')
sol_KS = sp.solve([Dpp + nk - z, DpGp + nv - z - s, nv], [z, nk, nv], dict=True)[0]
sol_V = sp.solve([Dpp + nk - z, DpGp + nv - z - s, nk], [z, nk, nv], dict=True)[0]
K = sp.expand(Dpp - DpGp + s)
print('KS form : z =', sol_KS[z], ' n_kin =', sol_KS[nk], ' (= -K:', sp.simplify(sol_KS[nk] + K) == 0, ')')
print('vertex  : z =', sol_V[z], ' n_V =', sol_V[nv], ' (= K:', sp.simplify(sol_V[nv] - K) == 0, ')')
print('z_KS - z_vertex =', sp.simplify(sol_KS[z] - sol_V[z]), ' = -K:', sp.simplify(sol_KS[z] - sol_V[z] + K) == 0)
print('sigma direction (n_rho = sigma => s\' -> s\'+sigma): z_KS shifts by', sp.simplify(sol_KS[z].subs(s, s + sig) - sol_KS[z]),
      '; z_vertex shifts by', sp.simplify(sol_V[z].subs(s, s + sig) - sol_V[z]))
R = sp.Rational
data = {  # colour: (Delta_psipsi, K)   [E10/L2 + refL2b ; E11/E14 two-code]
    'C2^2': (-(121*xi**2 - 412*xi + 5651) / R(2880), (3*xi**2 + 519*xi + 4558) / R(1440)),
    'C2CA': ((66229 + 12762*xi - 591*xi**2) / R(17280), -(381*xi**2 + 9963*xi + 84136) / R(17280)),
    'CA^2': (0, (73*xi**2 + 994*xi + 8853) / R(7680)),
    'C2S2': (-(2679*xi**2 + 1792*xi + 55129) / R(43200), (16779 + 92*xi - 471*xi**2) / R(43200)),
    'CAS2': (0, (519*xi**2 + 712*xi - 16231) / R(86400))}
claim = {'C2^2': -(127*xi**2 + 626*xi + 14767) / R(2880), 'C2CA': (30073 + 4545*xi - 42*xi**2) / R(3456),
         'CA^2': -(73*xi**2 + 994*xi + 8853) / R(7680), 'C2S2': -(552*xi**2 + 471*xi + 17977) / R(10800),
         'CAS2': -(519*xi**2 + 712*xi - 16231) / R(86400)}
ok = True
for c, (dpp, k) in data.items():
    zks = sp.factor(dpp - k)
    good = sp.simplify(zks - claim[c]) == 0
    ok &= good
    print('%-5s z_KS = %-45s xi=1: %-8s claim %s' % (c, zks, zks.subs(xi, 1), 'OK' if good else 'MISMATCH'))
z1 = (7 + 5*xi) / R(6)
lin = sp.factor(claim['C2^2'] + z1**2 / 2)
trH4 = (873*xi**2 + 2174*xi - 12807) / R(2880); trH22 = -(552*xi**2 + 471*xi + 4477) / R(10800)
print('C2^2 linear =', lin, ' = Track H Y^4:', sp.simplify(lin - trH4) == 0)
print('C2S2 KS - Track H Y^2TrY^2 =', sp.simplify(claim['C2S2'] - trH22))
ok &= sp.simplify(lin - trH4) == 0 and sp.simplify(claim['C2S2'] - trH22 + R(5, 4)) == 0
# consistency of the -5/4 with E10's -5/6 (self-energy) and L3's 5/12 (K):
print('-5/6 - 5/12 =', R(-5, 6) - R(5, 12))
print('summary:', 'PASS' if ok else 'FAIL')
