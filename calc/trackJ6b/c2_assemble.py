"""Track J6b: broken-phase SM side of the charged-current (beta-decay / muon-decay) matching, BMHV minus NDR.

Input: c1_vertex.out (FORM): BMHV - NDR of the one-loop self-energy slope (dS), abelian vertex (dV) and the
non-abelian triangle with conventional (dTc) or background-field (dTf) three-gauge vertex, zero external momenta,
common IR mass, finite and local; units 1/16pi^2; general gauge parameter per internal boson.

Assembly (on-shell LSZ amplitude of psibar gammabar^rho P_X psi W^a_rho at q = 0, massless first generation):
   Delta_X^a = sum_b dV_X[b] + i sum_{b,c} f^{abc} dT_X[b,c] + 1/2 {sum_b dS_X[b], T_X^a} + CT_X^a
   CT_X^a    = G_X^a - 1/2 {K_X, T_X^a} = y_X^a + 1/2 [K_X, T_X^a]      (E16: 16pi^2 K = -kappa, 16pi^2 G = 16pi^2 K T + y)
Bosons in the mass basis: G1..8, W1, W2, Z, A.  Diagrams with Goldstone or Higgs lines couple to the external
first-generation fermions with Yukawa strength and are dropped (O(m_f^2/M_W^2)); masses of W, Z enter only UV-finite
remainders, which contribute O(eps) to BMHV - NDR (see the note), so the massless-boson building blocks are exact for the
scheme difference.  The boxes are UV finite and drop out of BMHV - NDR for the same reason.
"""
import itertools
import re
import sympy as sp

# ------------------------------------------------------------------ FORM output
def grab(fn, names):
    txt = open(fn).read()
    out = {}
    for nm in names:
        body = txt.split('   %s =' % nm)[1].split(';')[0]
        out[nm] = sp.expand(sp.sympify(body.replace('\n', ' ')))
    return out

l1, r1, h1, l2, r2, h2, aL, aR, xb, xc, ep, L0 = sp.symbols('l1 r1 h1 l2 r2 h2 aL aR xb xc ep L0')
F = grab('c1_vertex.out', ['sn', 'vn', 'tcN', 'tfN', 'dSL', 'dSR', 'dVL', 'dVR', 'dTcL', 'dTcR', 'dTfL', 'dTfR'])

# ------------------------------------------------------------------ pole checks (NDR, vector-like, xb = xc = xi)
xi = sp.Symbol('xi')
def pole(e):
    return sp.expand(e.coeff(ep, -1).subs({xb: xi, xc: xi}))
CA, CF = sp.Symbol('C_A'), sp.Symbol('C_F')
abel = pole(F['vn']) * (CF - CA / 2) + pole(F['sn']) * CF     # vertex T^b T^a T^b + 1/2{S,T}
print('NDR pole checks (units 1/(16 pi^2 eps), coefficient of T^a):')
print('  abelian vertex + WF       :', sp.factor(abel))
print('  + conventional triangle   :', sp.factor(abel + pole(F['tcN']) * CA / 2),
      '   [expected Z_1F/Z_2F - 1 = -(3+xi)/4 C_A  =>  +(3+xi)/4 C_A]')
print('  + background-field triangle:', sp.factor(abel + pole(F['tfN']) * CA / 2), '   [expected 0: Z_g Z_A^(1/2) = 1]')
assert sp.expand(abel + pole(F['tcN']) * CA / 2 - (3 + xi) / 4 * CA) == 0
assert sp.expand(abel + pole(F['tfN']) * CA / 2) == 0
for nm in ['dSL', 'dSR', 'dVL', 'dVR', 'dTcL', 'dTcR', 'dTfL', 'dTfR']:
    assert F[nm].has(ep) is False and F[nm].has(L0) is False, nm
print('  BMHV - NDR blocks are finite and IR-scale independent: ok\n')

# ------------------------------------------------------------------ SM, first generation, Dirac pairing
g, gs, sw = sp.symbols('g g_s s_W', positive=True)
cw = sp.sqrt(1 - sw**2)
e = g * sw
cs, cg, cz = sp.symbols('c_s c_gamma c_Z')
xg, xW, xZ, xA = sp.symbols('xi_g xi_W xi_Z xi_A')
N = 8                       # (u_r,u_g,u_b,d_r,d_g,d_b,nu,e)
Z8 = sp.zeros(N, N)
def diag(v):
    return sp.diag(*v)
T3 = diag([sp.Rational(1, 2)] * 3 + [-sp.Rational(1, 2)] * 3 + [sp.Rational(1, 2), -sp.Rational(1, 2)])
Q = diag([sp.Rational(2, 3)] * 3 + [-sp.Rational(1, 3)] * 3 + [0, -1])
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
    L3 = sp.Matrix(lam[k]) / 2
    for off in (0, 3):
        M[off:off + 3, off:off + 3] = L3
    return M

def bosons(scheme):
    """name -> (T_L, T_R, That, xi_b, family)"""
    B = {}
    for k in range(1, 9):
        B['G%d' % k] = (gs * tcol(k), gs * tcol(k), scheme['cs'] * gs * tcol(k), xg, 'gluon')
    for k in (1, 2):
        B['W%d' % k] = (g * tau(k) / 2, Z8, Z8, xW, 'W')
    B['Z'] = ((g / cw) * (T3 - sw**2 * Q), -(g / cw) * sw**2 * Q, -scheme['cz'] * e * (sw / cw) * Q, xZ, 'Z')
    B['A'] = (e * Q, e * Q, scheme['cg'] * e * Q, xA, 'photon')
    return B

# structure constants with couplings absorbed: [T^a,T^b] = i f^{abc} T^c (checked below on T_L (+) T_R)
names = ['G%d' % k for k in range(1, 9)] + ['W1', 'W2', 'Z', 'A']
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

S_ref = {'cs': 0, 'cg': 0, 'cz': 0}
Bref = bosons(S_ref)
for a, b in itertools.combinations(names, 2):
    for X in (0, 1):
        lhs = Bref[a][X] * Bref[b][X] - Bref[b][X] * Bref[a][X]
        rhs = sp.I * sum((fabc(a, b, c) * Bref[c][X] for c in names), Z8)
        assert sp.simplify(lhs - rhs) == Z8, (a, b, X)
print('Lie algebra (G, W1, W2, Z, A; L and R) with couplings absorbed: ok')

# ------------------------------------------------------------------ word -> matrix
def word_matrix(expr, mats, extra=None):
    """expr: polynomial in tags; mats: {'1': (L,R,H), '2': (L,R,H)}; extra: {'a': (aL, aR)}.
    Matrix order along the line: vertex 2 (left) ... [external a] ... vertex 1 (right)."""
    res = Z8
    poly = sp.Poly(expr, l1, r1, h1, l2, r2, h2, aL, aR)
    gens = poly.gens
    for mon, coeff in poly.terms():
        d = dict(zip(gens, mon))
        M1 = [mats['1'][i] for i, s in enumerate((l1, r1, h1)) if d[s]]
        M2 = [mats['2'][i] for i, s in enumerate((l2, r2, h2)) if d[s]]
        Ma = [extra[i] for i, s in enumerate((aL, aR)) if d[s]] if extra else []
        assert len(M1) == 1 and len(M2) == 1 and len(Ma) <= 1
        M = M2[0] * (Ma[0] if Ma else sp.eye(N)) * M1[0]
        res = res + coeff * M
    return res

# ------------------------------------------------------------------ E16 counterterm, xi -> xi_b inside the boson sum
def e16(B, a, X):
    """returns (y_X^a, x_X^a = [kappa_X, T_X^a], kappa_X) in units 1/16pi^2"""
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

# ------------------------------------------------------------------ amplitude
def amplitude(B, a, X, gauge, parts=False):
    TL, TR = B[a][0], B[a][1]
    Ta = TL if X == 'L' else TR
    dS = F['dS' + X]
    dV = F['dV' + X]
    dT = F[('dTf' if gauge == 'BF' else 'dTc') + X]
    out = {}
    def add(key, M):
        out[key] = out.get(key, Z8) + M
    for b in names:
        bL, bR, bH, xb_, fam = B[b]
        mats = {'1': (bL, bR, bH), '2': (bL, bR, bH)}
        add('V:' + fam, word_matrix(dV.subs(xb, xb_), mats, (TL, TR)))
        S = word_matrix(dS.subs(xb, xb_), mats)
        add('S:' + fam, (S * Ta + Ta * S) / 2)
    for b in names:
        for c in names:
            fv = fabc(a, b, c)
            if fv == 0:
                continue
            mats = {'1': B[b][:3], '2': B[c][:3]}
            fam = 'tri:' + '-'.join(sorted([B[b][4], B[c][4]]))
            add(fam, sp.I * fv * word_matrix(dT.subs({xb: B[b][3], xc: B[c][3]}), mats))
    y, x, kap = e16(B, a, X)
    add('CT:y', y)
    add('CT:-x/2', -x / 2)
    if parts:
        return out
    return sum(out.values(), Z8)

def simp(v):
    return sp.factor(sp.simplify(sp.expand(v)))

# entries: (u_r, d_r) and (nu, e) ; tree T_L^{W1} entry = g/2
iu, id_, inu, ie = 0, 3, 6, 7
def report(B, a, X, gauge, label, show_parts=False):
    P = amplitude(B, a, X, gauge, parts=True)
    tot = sp.expand(sum(P.values(), Z8))
    tot = tot.applyfunc(lambda z: sp.simplify(z))
    tree = g / 2 if a == 'W1' else None
    q = simp(tot[iu, id_] / (g / 2))
    l = simp(tot[inu, ie] / (g / 2))
    # anything outside the doublet entries of T^a ?
    mask = sp.zeros(N, N)
    for (i, j) in [(0, 3), (1, 4), (2, 5), (6, 7)]:
        mask[i, j] = mask[j, i] = 1
    other = [simp(tot[i, j]) for i in range(N) for j in range(N) if mask[i, j] == 0]
    other_ok = all(o == 0 for o in other)
    print('  %-26s %s : ubar W d / tree = %s ;  nubar W e / tree = %s ;  q - l = %s ; other entries zero: %s'
          % (label, X, q, l, simp(q - l), other_ok))
    if show_parts:
        for k in sorted(P):
            pq = simp(P[k][iu, id_] / (g / 2))
            pl = simp(P[k][inu, ie] / (g / 2))
            if pq != 0 or pl != 0:
                print('        %-22s q: %-60s l: %s' % (k, pq, pl))
    return q, l

schemes = {'S0': {'cs': 0, 'cg': 0, 'cz': 0}, 'S1': {'cs': 1, 'cg': 0, 'cz': 0}, 'S2': {'cs': 1, 'cg': 1, 'cz': 0},
           'S3': {'cs': 1, 'cg': 1, 'cz': 1}, 'gen': {'cs': cs, 'cg': cg, 'cz': cz}}

results = {}
print('\n=== (1) background-field gauge, common xi: Delta = BMHV - NDR of the on-shell q=0 vertex + WF + CT ===')
for sn, sc in schemes.items():
    B = bosons(sc)
    B = {k: v[:3] + (xi,) + v[4:] for k, v in B.items()}
    for X in ('L', 'R'):
        results[('BF', sn, X)] = report(B, 'W1', X, 'BF', 'BF %s' % sn, show_parts=(sn in ('S1', 'S2') and X == 'L'))
print('  W2 direction, generic scheme, L:')
B = {k: v[:3] + (xi,) + v[4:] for k, v in bosons(schemes['gen']).items()}
P = amplitude(B, 'W2', 'L', 'BF')
print('     all entries zero:', all(simp(z) == 0 for z in P))

print('\n=== (2) conventional R_xi gauge, E16 (background-field) counterterms, common xi ===')
for sn, sc in schemes.items():
    B = {k: v[:3] + (xi,) + v[4:] for k, v in bosons(sc).items()}
    for X in ('L', 'R'):
        results[('conv', sn, X)] = report(B, 'W1', X, 'conv', 'conv %s' % sn, show_parts=(sn == 'S2' and X == 'L'))

print('\n=== (3) conventional R_xi gauge with separate xi_g, xi_W, xi_Z, xi_A (genuinely broken-phase gauge fixing) ===')
for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
    B = bosons(schemes[sn])
    for X in ('L', 'R'):
        results[('conv4', sn, X)] = report(B, 'W1', X, 'conv', 'conv4 %s' % sn, show_parts=(sn == 'S1' and X == 'L'))

print('\n=== (3b) background-field vertex with separate xi_g, xi_W, xi_Z, xi_A (not background invariant; referee J6b) ===')
for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
    B = bosons(schemes[sn])
    for X in ('L', 'R'):
        results[('BF4', sn, X)] = report(B, 'W1', X, 'BF', 'BF4 %s' % sn)

print('\n=== (4) KSW comparison: y_KSW = y_E16 - (5+xi)/6 g^2 (C_A/2) T_L^a on the W vertices (S0, S1, S3 family) ===')
for sn in ('S0', 'S1', 'S3'):
    q, l = results[('conv', sn, 'L')]
    print('  conv %s: Delta + (y_KSW - y_E16) : q -> %s , l -> %s' % (sn, simp(q - (5 + xi) / 6 * g**2), simp(l - (5 + xi) / 6 * g**2)))
q, l = results[('conv', 'S2', 'L')]
print('  conv S2 (outside KSW family) with the same shift: q -> %s , l -> %s' % (simp(q - (5 + xi) / 6 * g**2), simp(l - (5 + xi) / 6 * g**2)))

print('\n=== (5) order-by-order split of the regularized difference (no counterterm), BF, common xi, S1 and S2, L ===')
print('     (see the per-part listing under (1); O(alpha_s) = V:gluon + S:gluon + CT gluon part)')
for sn in ('S0', 'S1', 'S2'):
    B = {k: v[:3] + (xi,) + v[4:] for k, v in bosons(schemes[sn]).items()}
    for X in ('L', 'R'):
        P = amplitude(B, 'W1', X, 'BF', parts=True)
        reg = sum((P[k] for k in P if not k.startswith('CT')), Z8)
        ct = sum((P[k] for k in P if k.startswith('CT')), Z8)
        def at(M):
            return simp(M[iu, id_] / (g / 2)), simp(M[inu, ie] / (g / 2))
        rq, rl = at(reg)
        cq, cl = at(ct)
        # gluon part only
        Bg = {k: (v if v[4] == 'gluon' else (Z8, Z8, Z8) + v[3:]) for k, v in B.items()}
        Bg_W = dict(Bg)
        for k in ('W1', 'W2'):
            Bg_W[k] = B[k]
        Pg = amplitude(Bg_W, 'W1', X, 'BF', parts=True)
        gq = simp(sum((Pg[k] for k in Pg if k.endswith('gluon')), Z8)[iu, id_] / (g / 2))
        yg, xg_, _ = e16(Bg_W, 'W1', X)
        # remove the pure-W part of the CT (W loops) to isolate the gluon CT
        BW = {k: (v if v[4] == 'W' else (Z8, Z8, Z8) + v[3:]) for k, v in B.items()}
        yW, xW_, _ = e16(BW, 'W1', X)
        cg_ = simp(((yg - xg_ / 2) - (yW - xW_ / 2))[iu, id_] / (g / 2))
        print('  %s %s: regularized q = %s, l = %s ; counterterm q = %s, l = %s' % (sn, X, rq, rl, cq, cl))
        print('        O(alpha_s): regularized %s , counterterm %s , sum %s' % (gq, cg_, simp(gq + cg_)))

print('\n=== (6) same-line HV artefact of the LEFT current (ubar gammabar P_L d), photon with T_L = T_R = That = eQ ===')
# LEFT: QED with the full D-dimensional vector coupling (BMHV), external four-dimensional current E = |u><d| (T_L), T_R = 0.
Eud = sp.zeros(N, N)
Eud[iu, id_] = 1
phot = (e * Q, e * Q, e * Q)
mats = {'1': phot, '2': phot}
art = {}
for X in ('L', 'R'):
    V = word_matrix(F['dV' + X].subs(xb, xi), mats, (Eud, Z8))
    S = word_matrix(F['dS' + X].subs(xb, xi), mats)
    Ta = Eud if X == 'L' else Z8
    art[X] = simp((V + (S * Ta + Ta * S) / 2)[iu, id_] / e**2)
QuQd = Q[iu, iu] * Q[id_, id_]
print('  coefficient of (ubar gb P_L d): %s  = %s * Q_u Q_d' % (art['L'], simp(art['L'] / QuQd)))
print('  coefficient of (ubar gb P_R d): %s  = %s * Q_u Q_d' % (art['R'], simp(art['R'] / QuQd)))
print('  => artefact = c_L P_L + c_R P_R = %s * Q_u Q_d * (ubar gb gamma5 d)  [P_L - P_R = -gamma5], vector part %s'
      % (simp(-(art['L'] - art['R']) / 2 / QuQd), simp((art['L'] + art['R']) / 2)))
assert simp(art['L'] - 2 * QuQd) == 0 and simp(art['R'] + 2 * QuQd) == 0
