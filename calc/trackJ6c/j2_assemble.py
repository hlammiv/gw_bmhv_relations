"""Track J6c: Slavnov-Taylor identity at one loop, conventional linear R_xi gauge, fermion sector, BMHV with
evanescent couplings That.  Decides E16 (background-field) versus KSW 2611.00141 (BRST) in conventional gauge and
gives the restoring counterterm for unequal gauge parameters xi_g, xi_W, xi_Z, xi_A.

Inputs
  j1_blocks.out (this directory, FORM): own Minkowski rules.  Antifield vertex Rbar c psi (BMHV - NDR, and NDR pole),
      rho-c pole, self-energy (convention check), Delta-inserted diagrams: alpha type (A1-A3: external ghost on the
      Delta vertex) and ghost-internal (G1, G2: external ghost on the ghost-gauge vertex).
  ../trackJ6b/c1_vertex.out (FORM, J6b): BMHV - NDR of self-energy (dS), abelian vertex (dV), triangle with the
      conventional (dTc) or background-field (dTf) three-gauge vertex.

Local functional language (units 1/16pi^2, fermion sector, D -> 4):
  Gamma > psibar gb^mu (sigma_X i d_mu + G_X^a A^a_mu) P_X psi + Rbar i c^a omega^a_X P_X psi
  b(Gamma)|_{c psibar psi} = i psibar { qslash [sigma T - G + omega - z T] + pslash [sigma T - T sigma + omega - omega^dag] } P psi
  (z = rho-c correction, bosonic, z_BMHV - z_NDR = 0).  [Delta.Gamma]_{c psibar psi} = i psibar (qslash Y + pslash X) P psi c.
  Regularized ST identity (quantum action principle), BMHV - NDR:
     (I)  Y_alpha + Y_ghost = sigma_reg T - G_reg + dOmega
     (II) X_alpha + X_ghost = [sigma_reg, T] + dOmega - dOmega^dag
  with sigma_reg = -dS, G_reg = dV + i f^{abc} dTc[b,c] (conventional gauge), dOmega = antifield vertex difference.
"""
import itertools
import sympy as sp

def grab(fn, names):
    txt = open(fn).read()
    out = {}
    for nm in names:
        body = txt.split('   %s =' % nm)[1].split(';')[0]
        loc = {k: sp.Symbol(k) for k in ('QQ', 'PP', 'L0', 'ep')}
        loc.update({k: sp.Symbol(k, real=True) for k in ('xb', 'xc')})
        out[nm] = sp.expand(sp.sympify(body.replace('\n', ' ').replace('i_', 'I'), locals=loc))
    return out

l1, r1, h1, l2, r2, h2, aL, aR, ep, L0 = sp.symbols('l1 r1 h1 l2 r2 h2 aL aR ep L0')
xb, xc = sp.symbols('xb xc', real=True)
la, ra, wL1, wR1, wL2, wR2, PP, QQ = sp.symbols('la ra wL1 wR1 wL2 wR2 PP QQ')
C1 = grab('../trackJ6b/c1_vertex.out', ['vn', 'sn', 'tcN', 'dSL', 'dSR', 'dVL', 'dVR', 'dTcL', 'dTcR', 'dTfL', 'dTfR'])
J = grab('j1_blocks.out', ['seN', 'afN', 'dseL', 'dseR', 'dafL', 'dafR', 'a1L', 'a1R', 'a2L', 'a2R', 'a3L', 'a3R',
                           'g1L', 'g1R', 'g2L', 'g2R', 'rh'])
xi = sp.Symbol('xi', real=True)
CA = sp.Symbol('C_A')

def ok(b, msg):
    print(('  [ok]   ' if b else '  [FAIL] ') + msg)
    assert b, msg

print('=== (0) conventions and NDR pole checks (own rules vs c1 / textbook) ===')
ok(all(sp.expand(J['dse' + X].coeff(PP) + C1['dS' + X]) == 0 for X in 'LR'),
   'own self-energy BMHV-NDR = -dS of c1 (sigma = -S, Gamma_2 = pslash(1-S)), word by word')
ok(sp.expand(J['seN'].coeff(PP).coeff(ep, -1) - xb) == 0, 'NDR self-energy pole sigma = +xi/eps (Z_2 = 1 - xi a/eps)')
# antifield vertex: Value = f^{dba} i J,  omega = -Value ; NDR word l2 l1 = T^d T^b ; i f^{dba} T^d T^b = -(C_A/2) T^a
om_pole = sp.expand(-sp.I * J['afN'].coeff(ep, -1) * (sp.I * CA / 2))      # omega = -i f^{dba} J T^d T^b, f^{dba}T^dT^b = (i/2) C_A T^a
# rho-c: Value = f^{cbe} f^{eba} i J = -C_A i J q ; z = coefficient of q
z_pole = sp.expand(-CA * sp.I * J['rh'].coeff(QQ).coeff(ep, -1))
print('  omega_pole (antifield vertex, coefficient of T^a/eps) =', sp.factor(om_pole.subs(xb, xi)),
      '  z_pole (rho-c) =', sp.factor(z_pole.subs(xb, xi)))
abel = (C1['vn'].coeff(ep, -1) * (sp.Symbol('C_F') - CA / 2) + C1['sn'].coeff(ep, -1) * sp.Symbol('C_F')).subs({xb: xi, xc: xi})
vst = sp.expand(abel + C1['tcN'].coeff(ep, -1).subs({xb: xi, xc: xi}) * CA / 2)
ok(sp.expand(vst - (om_pole - z_pole).subs(xb, xi)) == 0,
   'NDR Ward identity of poles: [V + S T]_pole (c1, conventional) = omega_pole - z_pole = (3+xi)/4 C_A')
ok(sp.expand(om_pole.subs(xb, xi) - xi * CA / 2) == 0 and sp.expand(z_pole.subs(xb, xi) + (3 - xi) * CA / 4) == 0,
   'omega_pole = xi/2 C_A (Z~_1 - 1 = -xi/2 C_A), z_pole = -(3-xi)/4 C_A (Z~_3 - 1)')
for nm in ['dafL', 'dafR', 'a1L', 'a1R', 'a2L', 'a2R', 'a3L', 'a3R', 'g1L', 'g1R', 'g2L', 'g2R']:
    assert not J[nm].has(ep) and not J[nm].has(L0), nm
ok(True, 'antifield BMHV-NDR and all Delta-inserted diagrams finite and IR-scale independent')
print('  dOmega words  L:', J['dafL'], '   R:', J['dafR'])

# ------------------------------------------------------------------ SM, first generation (as calc/trackJ6b)
g, gs, sw = sp.symbols('g g_s s_W', positive=True)
cw = sp.sqrt(1 - sw**2)
e = g * sw
cs, cg, cz = sp.symbols('c_s c_gamma c_Z', real=True)
xg, xW, xZ, xA = sp.symbols('xi_g xi_W xi_Z xi_A', real=True)
N = 8
Z8 = sp.zeros(N, N)
T3 = sp.diag(*([sp.Rational(1, 2)] * 3 + [-sp.Rational(1, 2)] * 3 + [sp.Rational(1, 2), -sp.Rational(1, 2)]))
Q = sp.diag(*([sp.Rational(2, 3)] * 3 + [-sp.Rational(1, 3)] * 3 + [0, -1]))
def tau(k):
    M = sp.zeros(N, N)
    s = {1: sp.Matrix([[0, 1], [1, 0]]), 2: sp.Matrix([[0, -sp.I], [sp.I, 0]])}[k]
    for (i, j) in [(0, 3), (1, 4), (2, 5), (6, 7)]:
        M[i, i], M[i, j], M[j, i], M[j, j] = s[0, 0], s[0, 1], s[1, 0], s[1, 1]
    return M
lam = [None,
       [[0, 1, 0], [1, 0, 0], [0, 0, 0]], [[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]], [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
       [[0, 0, 1], [0, 0, 0], [1, 0, 0]], [[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]], [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
       [[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]], [[1 / sp.sqrt(3), 0, 0], [0, 1 / sp.sqrt(3), 0], [0, 0, -2 / sp.sqrt(3)]]]
def tcol(k):
    M = sp.zeros(N, N)
    for off in (0, 3):
        M[off:off + 3, off:off + 3] = sp.Matrix(lam[k]) / 2
    return M
names = ['G%d' % k for k in range(1, 9)] + ['W1', 'W2', 'Z', 'A']
def bosons(sc, xis=None):
    xis = xis or {'gluon': xg, 'W': xW, 'Z': xZ, 'photon': xA}
    B = {}
    for k in range(1, 9):
        B['G%d' % k] = (gs * tcol(k), gs * tcol(k), sc['cs'] * gs * tcol(k), xis['gluon'], 'gluon')
    for k in (1, 2):
        B['W%d' % k] = (g * tau(k) / 2, Z8, Z8, xis['W'], 'W')
    B['Z'] = ((g / cw) * (T3 - sw**2 * Q), -(g / cw) * sw**2 * Q, -sc['cz'] * e * (sw / cw) * Q, xis['Z'], 'Z')
    B['A'] = (e * Q, e * Q, sc['cg'] * e * Q, xis['photon'], 'photon')
    return B
fsu3 = {(1, 2, 3): 1, (1, 4, 7): sp.Rational(1, 2), (1, 5, 6): -sp.Rational(1, 2), (2, 4, 6): sp.Rational(1, 2),
        (2, 5, 7): sp.Rational(1, 2), (3, 4, 5): sp.Rational(1, 2), (3, 6, 7): -sp.Rational(1, 2),
        (4, 5, 8): sp.sqrt(3) / 2, (6, 7, 8): sp.sqrt(3) / 2}
f = {}
def setf(a, b, c, v):
    for (p, s) in [((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1), ((b, a, c), -1), ((a, c, b), -1), ((c, b, a), -1)]:
        f[p] = s * v
for (a, b, c), v in fsu3.items():
    setf('G%d' % a, 'G%d' % b, 'G%d' % c, gs * v)
setf('W1', 'W2', 'Z', g * cw)
setf('W1', 'W2', 'A', e)
def fabc(a, b, c):
    return f.get((a, b, c), 0)
Bref = bosons({'cs': 0, 'cg': 0, 'cz': 0})
for a, b in itertools.combinations(names, 2):
    for X in (0, 1):
        lhs = Bref[a][X] * Bref[b][X] - Bref[b][X] * Bref[a][X]
        rhs = sp.I * sum((fabc(a, b, c) * Bref[c][X] for c in names), Z8)
        assert sp.simplify(lhs - rhs) == Z8, (a, b, X)
ok(True, 'Lie algebra (G, W1, W2, Z, A) with couplings absorbed, [T^a,T^b] = i f^{abc} T^c on T_L and T_R')

TAGS = (l1, r1, h1, l2, r2, h2, la, ra, aL, aR, wL1, wR1, wL2, wR2)
def word(expr, pos1, pos2, ext=None, w1=None, w2=None):
    """matrix of a tag polynomial: pos2 (left) ... ext ... pos1 (right); pos = (TL, TR, That); w = (WL, WR)"""
    expr = sp.expand(expr)
    if expr == 0:
        return Z8
    res = Z8
    poly = sp.Poly(expr, *TAGS)
    for mon, co in poly.terms():
        d = dict(zip(TAGS, mon))
        left, mid, right = [], [], []
        for s, i in ((l2, 0), (r2, 1), (h2, 2)):
            if d[s]:
                left.append(pos2[i])
        for s, i in ((wL2, 0), (wR2, 1)):
            if d[s]:
                left.append(w2[i])
        for s, i in ((l1, 0), (r1, 1), (h1, 2)):
            if d[s]:
                right.append(pos1[i])
        for s, i in ((wL1, 0), (wR1, 1)):
            if d[s]:
                right.append(w1[i])
        for s, i in ((la, 0), (ra, 1), (aL, 0), (aR, 1)):
            if d[s]:
                mid.append(ext[i])
        assert len(left) <= 1 and len(right) <= 1 and len(mid) <= 1
        M = sp.eye(N)
        for m in left + mid + right:
            M = M * m
        res = res + co * M
    return res

def Wmat(B, a, fb):
    TL, TR = B[a][0], B[a][1]
    Hf = B[fb][2]
    fH = sp.I * sum((fabc(a, fb, c) * B[c][2] for c in names), Z8)
    return (Hf * TL - TR * Hf + fH, Hf * TR - TL * Hf + fH)

def blocks(B, a, X):
    """all regularized pieces for external direction a, chirality X (matrices, units 1/16pi^2)"""
    TL, TR = B[a][0], B[a][1]
    Ta = TL if X == 'L' else TR
    out = {k: Z8 for k in ('sig', 'Greg', 'GregBF', 'dOm', 'Ya', 'Xa', 'Yg', 'Xg')}
    for b in names:
        pb = B[b][:3]
        sb = {xb: B[b][3]}
        out['sig'] += word(-C1['dS' + X].subs(sb), pb, pb)
        out['Greg'] += word(C1['dV' + X].subs(sb), pb, pb, ext=(TL, TR))
        out['GregBF'] += word(C1['dV' + X].subs(sb), pb, pb, ext=(TL, TR))
        # alpha diagrams: Value = i J = -(qslash Y + pslash X)  ->  Y = -i J_q, X = -i J_p
        A1 = J['a1' + X].subs(sb)
        out['Ya'] += word(-sp.I * A1.coeff(QQ), pb, pb, ext=(TL, TR))
        out['Xa'] += word(-sp.I * A1.coeff(PP), pb, pb, ext=(TL, TR))
        Wf = Wmat(B, a, b)
        A2, A3 = J['a2' + X].subs(sb), J['a3' + X].subs(sb)
        out['Ya'] += word(-sp.I * A2.coeff(QQ), pb, None, w2=Wf) + word(-sp.I * A3.coeff(QQ), None, pb, w1=Wf)
        out['Xa'] += word(-sp.I * A2.coeff(PP), pb, None, w2=Wf) + word(-sp.I * A3.coeff(PP), None, pb, w1=Wf)
    for b in names:
        for c in names:
            fv = fabc(a, b, c)
            if fv == 0:
                continue
            sbc = {xb: B[b][3], xc: B[c][3]}
            out['Greg'] += sp.I * fv * word(C1['dTc' + X].subs(sbc), B[b][:3], B[c][:3])
            out['GregBF'] += sp.I * fv * word(C1['dTf' + X].subs(sbc), B[b][:3], B[c][:3])
    for b in names:            # boson in the loop
        for d in names:        # internal ghost
            fv = fabc(d, b, a)
            if fv == 0:
                continue
            sb = {xb: B[b][3]}
            # antifield: omega = -f^{dba} i J ; word: d left (pos2), b right (pos1)
            out['dOm'] += -fv * sp.I * word(J['daf' + X].subs(sb), B[b][:3], B[d][:3])
            # ghost diagrams: Value = f^{dba} i J = -(qslash Y + pslash X)
            G1, G2 = J['g1' + X].subs(sb), J['g2' + X].subs(sb)
            for key, tag in (('Yg', QQ), ('Xg', PP)):
                out[key] += -fv * sp.I * (word(G1.coeff(tag), B[b][:3], B[d][:3]) + word(G2.coeff(tag), B[d][:3], B[b][:3]))
    out['Ta'] = Ta
    return out

def e16(B, a, X):
    """E16 formulas (trackJ6_electroweak.tex eqs. x, y, ct), xi -> xi_b in the boson sum: (y, x, kappa)"""
    TL, TR = B[a][0], B[a][1]
    dT = TR - TL
    kap, y = Z8, Z8
    for b in names:
        bL, bR, bH, xb_, _ = B[b]
        fH = sp.I * sum((fabc(a, b, c) * B[c][2] for c in names), Z8)
        if X == 'L':
            T, W, s = bL, bH * TL - TR * bH + fH, 1
        else:
            T, W, s = bR, bH * TR - TL * bH + fH, -1
        kap = kap - (2 + xb_) / 3 * bH * bH + (1 - xb_) / 6 * (T * bH + bH * T)
        y = y + (-(2 + xb_) / 3 * bH * W + (1 - xb_) / 6 * T * W
                 + s * ((5 + xb_) / 6 * T * dT * T + (1 - xb_) / 6 * (bH * dT * bH + 2 * T * dT * bH + bH * dT * T)))
    Ta = TL if X == 'L' else TR
    return y, kap * Ta - Ta * kap, kap

def zero(M):
    return all(sp.expand(z) == 0 or sp.simplify(sp.expand(z)) == 0 for z in M)
def dag(M):
    # hermitian conjugate; couplings, mixing angle and gauge parameters are real (0 < s_W < 1)
    return M.T.applyfunc(lambda z: sp.expand(z).subs(sp.I, -sp.I))

schemes = {'S0': {'cs': 0, 'cg': 0, 'cz': 0}, 'S1': {'cs': 1, 'cg': 0, 'cz': 0}, 'S2': {'cs': 1, 'cg': 1, 'cz': 0},
           'S3': {'cs': 1, 'cg': 1, 'cz': 1}, 'gen': {'cs': cs, 'cg': cg, 'cz': cz}}
DIRS = ['W1', 'W2', 'Z', 'A', 'G1', 'G8']
iu, id_, inu, ie = 0, 3, 6, 7
def simp(v):
    return sp.factor(sp.simplify(sp.expand(v)))

cache = {}
def get(sn, a, X, common):
    key = (sn, a, X, common)
    if key not in cache:
        B = bosons(schemes[sn])
        if common:
            B = {k: v[:3] + (xi,) + v[4:] for k, v in B.items()}
        cache[key] = (B, blocks(B, a, X))
    return cache[key]

print('\n=== (1) alpha-type Delta diagrams (own code, BRST rules) vs E16 y and x = [kappa, T] (xi -> xi_b) ===')
for sn in ('S0', 'S2', 'gen'):
    for common in (True, False):
        xdev = []
        for a in DIRS:
            for X in 'LR':
                B, P = get(sn, a, X, common)
                y, x, kap = e16(B, a, X)
                assert zero(P['Ya'] - y), (sn, a, X, common)
                if common:
                    assert zero(P['Xa'] - x), (sn, a, X)
                elif not zero(P['Xa'] - x):
                    xdev.append((a, X))
        ok(True, '%s, %s xi: Y_alpha = y_E16 for a in %s, L and R; X_alpha = [kappa,T] %s'
           % (sn, 'common' if common else 'separate', DIRS, 'exactly' if common else
              ('except ' + str(xdev) if xdev else 'exactly')))
B, P = get('S2', 'W1', 'L', False)
dX = P['Xa'] - e16(B, 'W1', 'L')[1]
print('  S2, separate xi, W1 L: X_alpha - [kappa,T] (q, l entries) =', simp(dX[iu, id_]), ',', simp(dX[inu, ie]),
      '  (the f^{abc}That^c terms of W^{ab} cancel in x only for a common xi)')

print('\n=== (2) regularized ST identity (c psibar psi component), conventional gauge, separate xi\'s ===')
for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
    for a in DIRS:
        for X in 'LR':
            B, P = get(sn, a, X, False)
            T = P['Ta']
            I_ = P['Ya'] + P['Yg'] - (P['sig'] * T - P['Greg'] + P['dOm'])
            II = P['Xa'] + P['Xg'] - (P['sig'] * T - T * P['sig'] + P['dOm'] - dag(P['dOm']))
            assert zero(I_), ('I', sn, a, X)
            assert zero(II), ('II', sn, a, X)
    ok(True, '%s: (I) qslash part and (II) pslash part hold as 8x8 matrices, a in %s, L and R' % (sn, DIRS))
print('  (three independent FORM inputs: c1 blocks dS, dV, dTc; antifield dOmega; Delta-inserted alpha + ghost diagrams)')

print('\n=== (3) the ghost diagrams and the antifield vertex on the W vertex (ratio to tree g/2), common xi ===')
for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
    B, P = get(sn, 'W1', 'L', True)
    yq, yl = simp(P['Yg'][iu, id_] / (g / 2)), simp(P['Yg'][inu, ie] / (g / 2))
    oq, ol = simp(P['dOm'][iu, id_] / (g / 2)), simp(P['dOm'][inu, ie] / (g / 2))
    rq = simp((sp.I * sum((fabc('W1', b, c) * word((C1['dTcL'] - C1['dTfL']).subs({xb: xi, xc: xi}), B[b][:3], B[c][:3])
                           for b in names for c in names if fabc('W1', b, c) != 0), Z8))[iu, id_] / (g / 2))
    print('  %-4s Y_ghost: q %-45s l %-45s | dOmega: q %-30s l %s | i f(dTc-dTf): q %s'
          % (sn, yq, yl, oq, ol, rq))
B, P = get('S0', 'W1', 'L', True)
ok(simp(P['Yg'][inu, ie] / (g / 2) + (5 - 2 * xi) / 12 * 2 * g**2) == 0 and
   simp(P['dOm'][inu, ie] / (g / 2) - xi / 4 * 2 * g**2) == 0,
   'S0 (That = 0): Y_ghost = -(5-2xi)/12 g^2 C_A, dOmega = +xi/4 g^2 C_A (C_A = 2), so Y_ghost - dOmega = -(5+xi)/6 g^2 C_A/2')

print('\n=== (4) KSW antifield counterterm: -i dF c Rbar [T_chi - That] psi, dF = -(xi/4) C_2(G)  vs  -dOmega ===')
# KSW eq. (SM-S_fct_ext) and App.: relative to the tree source term the counterterm is dF * (T_chi^a - That^a),
# with C_2 of the simple factor of a: g^2 C_A(SU2) = 2 g^2 for W1, W2 (That^W = 0 in KSW), g_s^2 * 3 for gluons.
# Only the W and gluon directions; KSW's family: c_gamma = c_Z.
for sn in ('S0', 'S1', 'S3'):
    for a, C2 in (('W1', 2 * g**2), ('W2', 2 * g**2), ('G1', 3 * gs**2), ('G8', 3 * gs**2)):
        for X in 'LR':
            B, P = get(sn, a, X, True)
            TX = P['Ta']
            Ksw = -(xi / 4) * C2 * (TX - B[a][2])
            assert zero(Ksw + P['dOm']), (sn, a, X)
    ok(True, '%s, common xi: -dOmega = KSW finite source counterterm for W1, W2, G1, G8, L and R (incl. (1-c_QCD))' % sn)
B, P = get('S2', 'W1', 'L', True)
print('  S2 (outside KSW family): -dOmega on W1, L, ratio to tree: q %s, l %s ; KSW form would give -xi/2 g^2 for both'
      % (simp(-P['dOm'][iu, id_] / (g / 2)), simp(-P['dOm'][inu, ie] / (g / 2))))
print('  photon direction: dOmega = 0 in every scheme?',
      all(zero(get(sn, 'A', X, False)[1]['dOm']) for sn in ('S0', 'S1', 'S2', 'S3', 'gen') for X in 'LR'))
for sn in ('S0', 'S2'):
    B, P = get(sn, 'Z', 'L', False)
    print('  %s Z direction, L, separate xi: dOmega diag(u,d,nu,e) =' % sn, [simp(P['dOm'][i, i]) for i in (iu, id_, inu, ie)])

print('\n=== (5) which counterterm restores the ST identity in conventional gauge? (totals = regularized + counterterm) ===')
print('  b S_fct|_{c psibar psi}:  Y_ct = K T - G + Omega ,  X_ct = [K,T] + Omega - Omega^dag ; ST needs Y_reg+Y_ct = X_reg+X_ct = 0')
def cocycle(B, Om):
    """[Om^a,T^b] + [T^a,Om^b] - i f^{abc} Om^c on the L sector, a,b in W1,W2,Z,A ; Om: dict a -> L matrix"""
    bad = []
    ew = ['W1', 'W2', 'Z', 'A']
    for a, b in itertools.combinations(ew, 2):
        Ta, Tb = B[a][0], B[b][0]
        C = Om[a] * Tb - Tb * Om[a] + Ta * Om[b] - Om[b] * Ta - sp.I * sum((fabc(a, b, c) * Om[c] for c in ew), Z8)
        if not zero(C):
            bad.append((a, b))
    return bad
def Rtri(B, a, X):
    """i f^{abc} (dTc - dTf)[b,c]: the conventional-minus-BF triangle (J6b), the KSW - E16 difference on W"""
    return sp.I * sum((fabc(a, b, c) * word((C1['dTc' + X] - C1['dTf' + X]).subs({xb: B[b][3], xc: B[c][3]}), B[b][:3], B[c][:3])
                       for b in names for c in names if fabc(a, b, c) != 0), Z8)
B, _ = get('S0', 'W1', 'L', True)
ok(zero(Rtri(B, 'W1', 'L') - (5 + xi) / 6 * g**2 * B['W1'][0]),
   'i f(dTc - dTf) on W1, L = (5+xi)/6 g^2 (C_A/2) T_L^W1 = KSW - E16 difference quoted in E16')
for sn in ('S0', 'S1', 'S3', 'S2'):
    for label in ('E16', 'KSW'):
        res = []
        for a in ('W1', 'W2', 'Z', 'A'):
            for X in 'LR':
                B, P = get(sn, a, X, True)
                T = P['Ta']
                y, x, kap = e16(B, a, X)
                K = -kap
                G = K * T + y
                Om = Z8
                if label == 'KSW':
                    G = G - Rtri(B, a, X)
                    Om = -P['dOm']          # = KSW finite source counterterm in S0, S1, S3, checked in (4)
                Yt = P['Ya'] + P['Yg'] + K * T - G + Om
                Xt = P['Xa'] + P['Xg'] + K * T - T * K + Om - dag(Om)
                res.append((a, X, zero(Yt), zero(Xt), Yt))
        allok = all(r[2] and r[3] for r in res)
        Y1 = [r[4] for r in res if r[0] == 'W1' and r[1] == 'L'][0]
        print('  %s %-4s (E16: G = KT + y, no source ct; KSW: G = E16 - i f(dTc-dTf), source ct = -dOmega): ST holds: %-5s'
              ' W1 L residue Y_tot/tree: q %s , l %s' % (sn, label, allok, simp(Y1[iu, id_] / (g / 2)), simp(Y1[inu, ie] / (g / 2))))
        if sn in ('S0', 'S1', 'S3', 'S2'):
            assert allok == (label == 'KSW')
B, _ = get('S0', 'W1', 'L', True)
print('  nilpotency (c c Rbar psi component): omega_tot must be a coboundary [T^a, Y]  (c c psi* psi part of b Gamma = 0)')
print('     E16, no source ct (omega_tot = dOmega): failing pairs', cocycle(B, {a: get('S0', a, 'L', True)[1]['dOm'] for a in ('W1', 'W2', 'Z', 'A')}))
print('     KSW / ours (omega_tot = 0): trivially satisfied')
print('  The Z-vertex shift implied for KSW (prediction, not compared with their paper): i f(dTc-dTf) on Z, L, diag(u,d,nu,e)/(g/c_W):',
      [simp(Rtri(B, 'Z', 'L')[i, i] / (g / cw)) for i in (iu, id_, inu, ie)], ' R:', zero(Rtri(B, 'Z', 'R')))
# referee J6c revision 1/5: the photon and Z directions in conventional gauge.  Since f^{A W1 W2} = e, the KSW - E16
# vertex shift also acts on the photon (so G^A = K e Q is a background-field statement only), and the source
# counterterm on A and Z is the SU(2) Casimir term of the symmetric basis: xi_W/2 g^2 (e T3, g c_W T3) P_L.
for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
    B, _ = get(sn, 'A', 'L', True)
    assert zero(Rtri(B, 'A', 'L') - (5 + xi) / 6 * g**2 * e * T3) and zero(Rtri(B, 'A', 'R')), sn
    assert zero(Rtri(B, 'Z', 'L') - (5 + xi) / 6 * g**2 * g * cw * T3) and zero(Rtri(B, 'Z', 'R')), sn
ok(True, 'S0-S3, gen, common xi: i f(dTc-dTf) on A = (5+xi)/6 g^2 e T3 P_L, on Z = (5+xi)/6 g^2 g c_W T3 P_L: '
   'in conventional gauge the photon vertex counterterm is K e Q - (5+xi)/6 g^2 e T3 P_L, not K e Q')
for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
    for a, cpl in (('A', e), ('Z', g * cw)):
        assert zero(get(sn, a, 'L', False)[1]['dOm'] - xW / 2 * g**2 * cpl * T3), (sn, a)
        assert zero(get(sn, a, 'R', False)[1]['dOm']), (sn, a)
ok(True, 'S0-S3, gen, separate xi: dOmega on A = xi_W/2 g^2 e T3 P_L, on Z = xi_W/2 g^2 g c_W T3 P_L '
   '(= minus KSW source ct in the symmetric basis, C_2(SU2) = 2 g^2 along W3; U(1)_Y part has none)')

print('\n=== (6) restoring counterterm in conventional gauge for any (xi_g, xi_W, xi_Z, xi_A) and any (c_s, c_gamma, c_Z) ===')
print('  choice: K = E16 kinetic counterterm (xi -> xi_b);  sigma_tot = K + sigma_reg ;')
print('          Omega = -dOmega + 1/2 [T^a, sigma_tot] ;  G = 1/2 {sigma_tot, T^a} - G_reg(conventional)')
summary = {}
def restoring(B, P, a, X):
    T = P['Ta']
    y, x, kap = e16(B, a, X)
    K = -kap
    st = K + P['sig']
    Om = -P['dOm'] + (T * st - st * T) / 2
    G = (st * T + T * st) / 2 - P['Greg']
    return K, G, Om, st, y
for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
    for a in ('W1', 'W2', 'Z', 'A', 'G1'):
        for X in 'LR':
            B, P = get(sn, a, X, False)
            T = P['Ta']
            K, G, Om, st, y = restoring(B, P, a, X)
            Yt = P['Ya'] + P['Yg'] + K * T - G + Om
            Xt = P['Xa'] + P['Xg'] + K * T - T * K + Om - dag(Om)
            assert zero(Yt) and zero(Xt), (sn, a, X)
            Delta = P['Greg'] + G - (st * T + T * st) / 2      # J6b on-shell q = 0 vertex: G_tot - 1/2{sigma_tot, T}
            assert zero(Delta)
            summary[(sn, a, X)] = (G - (K * T + y), Om, st, P['dOm'])
    B = bosons(schemes[sn])
    bad = cocycle(B, {a: summary[(sn, a, 'L')][1] + summary[(sn, a, 'L')][3] for a in ('W1', 'W2', 'Z', 'A')})
    ok(not bad, '%s: ST (c psibar psi, both momentum structures) restored for W1, W2, Z, A, G1 (L, R); on-shell q=0 vertex '
       'Delta = 0 for quarks and leptons; omega_tot = 1/2[T, sigma_tot] is a coboundary (nilpotency ok)' % sn)

print('\n  G_conv - G_E16(xi -> xi_b) on the W1 vertex, ratio to tree g/2, L (R entries: zero?):')
for sn in ('S0', 'S1', 'S2', 'S3'):
    dG = summary[(sn, 'W1', 'L')][0]
    print('   %s  q: %s\n       l: %s\n       q - l: %s ;  R zero: %s' % (sn, simp(dG[iu, id_] / (g / 2)), simp(dG[inu, ie] / (g / 2)),
          simp((dG[iu, id_] - dG[inu, ie]) / (g / 2)), zero(summary[(sn, 'W1', 'R')][0])))
print('\n  antifield counterterm Omega on W1, L, ratio to tree g/2 (q, l), separate xi:')
for sn in ('S0', 'S1', 'S2', 'S3'):
    Om = summary[(sn, 'W1', 'L')][1]
    print('   %s  q: %s ;  l: %s' % (sn, simp(Om[iu, id_] / (g / 2)), simp(Om[inu, ie] / (g / 2))))
print('\n  common xi, S2: G_conv - G_E16 on W1 L (q, l) and Omega (q, l):')
B, P = get('S2', 'W1', 'L', True)
K, G, Om, st, y = restoring(B, P, 'W1', 'L')
dG = G - (K * P['Ta'] + y)
print('    ', simp(dG[iu, id_] / (g / 2)), ',', simp(dG[inu, ie] / (g / 2)), ' |', simp(Om[iu, id_] / (g / 2)), ',', simp(Om[inu, ie] / (g / 2)))
print('  sigma_tot (E16 K + regularized) on the lepton doublet, separate xi, S0 (non-commuting part when xi_Z != xi_A):')
st = summary[('S0', 'W1', 'L')][2]
print('    nu:', simp(st[inu, inu]), '   e:', simp(st[ie, ie]), '   nu - e:', simp(st[inu, inu] - st[ie, ie]))
