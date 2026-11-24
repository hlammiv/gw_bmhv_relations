# Referee J6e (a): tree and KSW (2611.00141) finite Higgs-sector counterterms in the broken phase,
# transcribed by the referee from main.tex (Eq. SM-S1_fct_Higgs_expanded, l.1877-1905, and the
# App. Finite_CountertermCoeffs_Expanded, Higgs Sector, l.3586-3667; h_i, varrho_i l.2559-2574).
# General one generation, real Yukawas yu, yd, yl kept; broken phase phi = (G+, (v+h+iG0)/sqrt2).
# Quadratic Lagrangian  L = 1/2 Z_ij ds_i.ds_j + X_{A i} V_A.ds_i + 1/2 M_AB V_A.V_B .
import sympy as sp

v, g, gp = sp.symbols('v g gp', positive=True)
yu, yd, yl, Nc = sp.symbols('y_u y_d y_l N_c', real=True)
h, G0, G1, G2 = sp.symbols('h G0 G1 G2', real=True)
dh, dG0, dG1, dG2 = sp.symbols('dh dG0 dG1 dG2', real=True)
B, W1, W2, W3 = sp.symbols('B W1 W2 W3', real=True)
I = sp.I
s2 = sp.sqrt(2)
phi = [(G1 + I * G2) / s2, (v + h + I * G0) / s2]
dphi = [(dG1 + I * dG2) / s2, (dh + I * dG0) / s2]
phic = [sp.conjugate(x) for x in phi]
dphic = [sp.conjugate(x) for x in dphi]
W = [W1, W2, W3]
Mx = sp.Matrix
s1 = Mx([[0, 1], [1, 0]]); s2m = Mx([[0, -I], [I, 0]]); s3 = Mx([[1, 0], [0, -1]]); one = sp.eye(2)
t = [s1 / 2, s2m / 2, s3 / 2]
sp12 = (s1 + I * s2m) / 2; sm12 = (s1 - I * s2m) / 2
sp03 = (one + s3) / 2; sm03 = (one - s3) / 2
YS = sp.Rational(1, 2)
def acom(a, b): return a * b + b * a
def com(a, b): return a * b - b * a

# Yukawa traces (one generation, real)
H2Y = yl**2 + Nc * (yd**2 + yu**2)
H2DU = Nc * 2 * yd * yu
H2LDU = yl**2 + Nc * (yd**2 + yu**2)
TrUD = yu * yd
h1 = -sp.Rational(19, 48) * H2Y + sp.Rational(1, 12) * H2DU
h2 = sp.Rational(7, 48) * H2Y + sp.Rational(1, 12) * H2DU
h3 = sp.Rational(5, 48) * H2Y - sp.Rational(1, 12) * H2DU
h4 = sp.Rational(3, 48) * H2Y
r0 = (H2LDU - 4 * Nc * TrUD) / 6
r1 = (H2LDU - Nc * TrUD) / 6
r2 = H2LDU / 4
r3 = (H2LDU + 2 * Nc * TrUD) / 12

# coefficients (App. Finite_CountertermCoeffs_Expanded, Higgs sector)
dF_phi = H2DU / 6 * s3
dF_Bm = -sp.Rational(2, 3) * gp * YS * (H2Y * sm03 + H2DU / 4 * s3)
dF_Wm = [g / 6 * ((H2Y - H2DU / 2) * acom(t[A], s3) - 2 * H2Y * t[A]) for A in range(3)]
dF_Wp = [-g / 4 * H2DU * com(t[A], s3) for A in range(3)]
dF_ppBB = 2 * gp**2 * YS**2 * (h1 * one - 2 * h2 * sm03 + 2 * h3 * s3 + h4 * (one - 6 * sp03))
dF_ppBW = [2 * gp * g * YS * (2 * h1 * t[A] + h2 * (acom(t[A], s3) - 2 * s3 * t[A] * s3)
           + 2 * h3 * acom(t[A], s3)
           + h4 * (2 * t[A] + acom(t[A], s3) + 2 * s3 * t[A] * s3 - 16 * sp12 * t[A] * sm12)) for A in range(3)]
def dFppWW(A, Bb):
    ta, tb = t[A], t[Bb]
    return g**2 * (h1 * acom(ta, tb)
                   + h2 * (ta * s3 * tb + tb * s3 * ta - s3 * acom(ta, tb) * s3)
                   + h3 * (s3 * acom(ta, tb) + acom(ta, tb) * s3)
                   + h4 * (s3 * ta * s3 * tb + s3 * tb * s3 * ta + ta * s3 * tb * s3 + tb * s3 * ta * s3
                           + s3 * ta * s3 * tb * s3 + s3 * tb * s3 * ta * s3
                           - 8 * sp12 * ta * sm03 * tb * sm12 - 8 * sp12 * tb * sm03 * ta * sm12))
dF_pp = -H2LDU / 6
dF_ppB = -gp * YS * H2LDU
dF_ppW = [-g / 2 * H2LDU * (t[A] - acom(t[A], s3) / 2 + sp12 * t[A] * sp12 - sp03 * t[A] * sm03)
          + g * r0 * (com(t[A], s3) / 2 - sp12 * t[A] * sp12 + sp03 * t[A] * sm03) for A in range(3)]
dF_qqBB = 2 * gp**2 * YS**2 * r2
dF_qqBW = [2 * gp * g * YS * (2 * r1 * sp12 * t[A] * sp12 + 2 * r2 * (sm03 * t[A] * sm03 + sm03 * t[A] * sp03)
           + r3 * (sp12 * t[A] * sp12 - sm03 * t[A] * sp03)) for A in range(3)]
def dFqqWW(A, Bb):
    ta, tb = t[A], t[Bb]
    return g**2 * (r1 * sp12 * acom(ta, tb) * sp12 + r2 * (sm03 * acom(ta, tb) * sm03 + sm03 * acom(ta, tb) * sp03)
                   + r3 * (sp12 * ta * sp12 * tb + sp12 * tb * sp12 * ta - sm03 * ta * sp03 * tb - sm03 * tb * sp03 * ta))

def bil(Mt, a, b):  # sum a_i^* ... : a, b lists, Mt matrix: sum_ab a_a Mt_ab b_b
    return sum(a[i] * Mt[i, j] * b[j] for i in range(2) for j in range(2))

# ---- tree: (D phi)^dag (D phi), D = d + i T V, T_B = gp YS, T_W = g t
TV = gp * YS * B * one + sum((g * t[A] * W[A] for A in range(3)), sp.zeros(2, 2))
Dphi = [dphi[i] + I * sum(TV[i, j] * phi[j] for j in range(2)) for i in range(2)]
Dphic = [sp.conjugate(x) for x in Dphi]
Ltree = sp.expand(sum(Dphic[i] * Dphi[i] for i in range(2)))

# ---- KSW counterterm (times 16 pi^2); Box -> -d.d by parts at quadratic order
Lk = 0
Lk += -bil(dF_phi, dphic, dphi)
Lk += I * B * (bil(dF_Bm, dphic, phi) - bil(dF_Bm, phic, dphi))
for A in range(3):
    Lk += I * W[A] * (bil(dF_Wm[A], dphic, phi) - bil(dF_Wm[A], phic, dphi))
    Lk += I * W[A] * (bil(dF_Wp[A], dphic, phi) + bil(dF_Wp[A], phic, dphi))
Lk = Lk + B * B * bil(dF_ppBB, phic, phi)
for A in range(3):
    Lk += B * W[A] * bil(dF_ppBW[A], phic, phi)
    for Bb in range(3):
        Lk += W[A] * W[Bb] * bil(dFppWW(A, Bb), phic, phi)
# hypercharge-violating bracket + h.c.
Hv = 0
Hv += dF_pp * (-dphi[1] * dphi[1])
Hv += I * dF_ppB * B * dphi[1] * phi[1]
for A in range(3):
    Hv += I * W[A] * bil(dF_ppW[A], dphi, phi)
Hv += dF_qqBB * B * B * phi[1] * phi[1]
for A in range(3):
    Hv += B * W[A] * bil(dF_qqBW[A], phi, phi)
    for Bb in range(3):
        Hv += W[A] * W[Bb] * bil(dFqqWW(A, Bb), phi, phi)
LkHV = sp.expand(Hv + sp.conjugate(Hv))
LkHC = sp.expand(Lk)

flds = [h, G0, G1, G2]; dflds = [dh, dG0, dG1, dG2]; vecs = [B, W1, W2, W3]
vecnames = ['B', 'W1', 'W2', 'W3']; sn = ['h', 'G0', 'G1', 'G2']

def quad(L):
    """extract Z, X, M at quadratic order in fluctuations (v kept)"""
    L = sp.expand(L)
    eps = sp.Symbol('eps')
    sub = {x: eps * x for x in flds + dflds + vecs}
    Lq = sp.expand(L.subs(sub, simultaneous=True)).coeff(eps, 2)
    Z = {}; X = {}; M = {}
    for i, a in enumerate(dflds):
        for j, b in enumerate(dflds):
            c = Lq.coeff(a, 1).coeff(b, 1) if a != b else Lq.coeff(a, 2)
            Z[(sn[i], sn[j])] = sp.simplify(c if a != b else 2 * c)
    for i, a in enumerate(vecs):
        for j, b in enumerate(dflds):
            X[(vecnames[i], sn[j])] = sp.simplify(Lq.coeff(a, 1).coeff(b, 1))
        for j, b in enumerate(vecs):
            c = Lq.coeff(a, 1).coeff(b, 1) if a != b else Lq.coeff(a, 2)
            M[(vecnames[i], vecnames[j])] = sp.simplify(c if a != b else 2 * c)
    return Z, X, M

if __name__ == '__main__':
    import pickle
    out = {}
    for name, L in (('tree', Ltree), ('ksw_Ycons', LkHC), ('ksw_Yviol', LkHV)):
        out[name] = quad(L)
    # sanity: KSW counterterm hermitian (real Lagrangian)
    print('KSW L real:', sp.simplify(sp.im(sp.expand(LkHC + LkHV))) == 0)
    for name in out:
        Z, X, M = out[name]
        print('==', name)
        for k, val in Z.items():
            if val != 0: print('  Z', k, val)
        for k, val in X.items():
            if val != 0: print('  X', k, val)
        for k, val in M.items():
            if val != 0: print('  M', k, val)
    pickle.dump(out, open('a_ksw.pkl', 'wb'))
