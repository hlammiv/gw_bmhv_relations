"""Referee J6c: own assembly (does not import or read worker code/outputs).
Input: r1_loops.out (own FORM).  Units 1/16pi^2.
Gamma > psibar gb (sigma_X p + G^a_X A^a) P_X psi + Rbar i c^a omega^a_X P_X psi ; z: rho^mu d_mu c correction.
Criterion used for the verdict: BMHV + S_fct - NDR must be a symmetric (field-renormalisation) difference in the
fermion sector, because NDR obeys the ST identity for open fermion lines at one loop and the purely bosonic
O(g^2 C_A) functions have BMHV - NDR = 0.  On-shell q=0 vertex combination v = G - 1/2{sigma,T}.
"""
import itertools, re, sys
import sympy as sp

ep, L0 = sp.symbols('ep L0')
nh_s, kb2, kh2, dinv = sp.symbols('nh kb2 kh2 dinv')
tags = sp.symbols('l1 r1 h1 l2 r2 h2 l3 r3 h3 la ra')
l1, r1, h1, l2, r2, h2, l3, r3, h3, la, ra = tags
xb, xc = sp.symbols('xb xc')
ef, pf, qf = sp.symbols('ef pf qf')

def load(fn):
    txt = open(fn).read()
    out = {}
    for m in re.finditer(r'^\s+(\w+) =\s*\n(.*?);', txt, re.S | re.M):
        body = m.group(2).replace('\n', ' ').replace('i_', 'I').replace('^', '**')
        body = body.replace('e.f', 'ef').replace('f.p', 'pf').replace('p.f', 'pf').replace('f.q', 'qf').replace('q.f', 'qf')
        loc = {str(s): s for s in list(tags) + [xb, xc, nh_s, kb2, kh2, dinv, ef, pf, qf]}
        out[m.group(1)] = sp.expand(sp.sympify(body, locals=loc))
    return out

D = 4 - 2 * ep
_cache = {}
def ifac(a, b, n):
    """int d^Dk/(2pi)^D (kb^2)^a (kh^2)^b dinv^n / (i/16pi^2)
       = M(a,b) Gamma(n-2+D/2) Gamma(eps)/(Gamma(D/2)Gamma(n)) (1+eps L0),
       M(a,b) = Gamma(2+a)Gamma(nh/2+b)Gamma(D/2)/(Gamma(2)Gamma(nh/2)Gamma(D/2+a+b)); Laurent series to O(eps^1)"""
    if (a, b, n) not in _cache:
        nh = -2 * ep
        s = a + b
        M = sp.gamma(2 + a) * sp.rf(nh / 2, b) / sp.rf(D / 2, s)       # Gamma ratios as rising factorials
        I = sp.rf(D / 2, n - 2) / sp.gamma(n) * sp.gamma(ep) * (1 + ep * L0)
        _cache[(a, b, n)] = sp.expand(sp.series(M * I, ep, 0, 2).removeO())
    return _cache[(a, b, n)]

def integ(expr):
    expr = sp.expand(expr)
    res = 0
    for term in sp.Add.make_args(expr):
        pw = term.as_powers_dict()
        a, b, n = int(pw.get(kb2, 0)), int(pw.get(kh2, 0)), int(pw.get(dinv, 0))
        c = term / (kb2**a * kh2**b * dinv**n)
        assert a + b == n - 2, ('not log', term)
        res += c.subs(nh_s, -2 * ep) * ifac(a, b, n)
    return res

def ser(x, order=1):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if sp.degree(t * ep**3, ep) - 3 < order))

R = load('r1_loops.out')
J = {}
for k, v in R.items():
    J[k] = ser(integ(v))
ones = {t: 1 for t in tags}

def fin(x):
    return sp.expand(x.coeff(ep, 0))
def pole(x):
    return sp.expand(x.coeff(ep, -1))

def ok(b, msg):
    print(('  [ok]   ' if b else '  [FAIL] ') + msg)
    if not b:
        ok.fails += 1
ok.fails = 0

print('=== (0) NDR pole Ward identity (common xi), own rules ===')
CF, CA = sp.symbols('C_F C_A'); xi = sp.Symbol('xi', real=True)
sN = pole(J['seL'].subs(ones)).coeff(pf).subs(xb, xi)
abN = pole(J['abL'].subs(ones)).coeff(ef).subs(xb, xi)
tcN = pole(J['tcL'].subs(ones)).coeff(ef).subs({xb: xi, xc: xi})
tfN = pole(J['tfL'].subs(ones)).coeff(ef).subs({xb: xi, xc: xi})
afN = pole(J['afL'].subs(ones)).subs(xb, xi)
rcN = pole(J['rc']).coeff(qf).subs(xb, xi)
sigma_p = sN * CF
G_p = abN * (CF - CA / 2) + tcN * sp.I * CA / 2          # f^{abc}T^bT^c = (i/2) C_A T^a
omega_p = -sp.I * afN * sp.I * CA / 2                      # omega = -i J f^{dba}T^dT^b
z_p = CA * rcN / 2                                         # rc carries tr(1)tr(1)/8 = 2 (no gammas)
print('  abN, tcN, tfN, afN =', [sp.simplify(v) for v in (abN, tcN, tfN, afN)])
print('  sigma_pole =', sp.factor(sigma_p), ' G_pole =', sp.factor(G_p), ' omega_pole =', sp.factor(omega_p), ' z_pole =', sp.factor(z_p))
ok(sp.simplify(sigma_p - xi * CF) == 0, 'sigma pole = xi C_F (Z_2 - 1 = -xi C_F)')
ok(sp.simplify(G_p - sigma_p - (omega_p - z_p)) == 0, 'G - sigma T = omega - z at pole level, all xi (fixes ghost/source signs)')
ok(sp.simplify(omega_p - xi * CA / 2) == 0 and sp.simplify(z_p + (3 - xi) * CA / 4) == 0, 'omega_pole = xi/2 C_A, z_pole = -(3-xi)/4 C_A')
GBF_p = abN * (CF - CA / 2) + tfN * sp.I * CA / 2
ok(sp.simplify(GBF_p - sigma_p) == 0, 'BF gauge: G_pole = sigma_pole T (Z_1 = Z_2 in background field gauge)')

# finite BMHV - NDR blocks as functions of tags (the NDR word is the all-tag-1 value times the T_X word)
def dfin(name, coef, ndrword):
    B = fin(J[name]) if coef == 1 else fin(J[name]).coeff(coef)
    N = fin(J[name].subs(ones)) if coef == 1 else fin(J[name].subs(ones)).coeff(coef)
    return sp.expand(B - N * ndrword)
blocks = {
    'seL': dfin('seL', pf, l2 * l1), 'seR': dfin('seR', pf, r2 * r1),
    'abL': dfin('abL', ef, l3 * la * l1), 'abR': dfin('abR', ef, r3 * ra * r1),
    'tcL': dfin('tcL', ef, l2 * l1), 'tcR': dfin('tcR', ef, r2 * r1),
    'tfL': dfin('tfL', ef, l2 * l1), 'tfR': dfin('tfR', ef, r2 * r1),
    'afL': dfin('afL', 1, l2 * l1), 'afR': dfin('afR', 1, r2 * r1),
}
for k in ['seL', 'seR', 'afL', 'afR', 'tcL', 'tfL']:
    print('  d%s =' % k, sp.factor_terms(sp.collect(blocks[k], [xb, xc])))
for k, v in blocks.items():
    assert not v.has(L0) and not v.has(ep), k
ok(True, 'all BMHV-NDR blocks finite and IR-scale independent')

# ------------------------------------------------------------------ SM, one family, own construction
g, gs, sw = sp.symbols('g g_s s_W', positive=True)
cw = sp.sqrt(1 - sw**2)
e = g * sw
cs, cg, cz = sp.symbols('c_s c_gamma c_Z', real=True)
xG, xW, xZ, xA = sp.symbols('xi_g xi_W xi_Z xi_A', real=True)
N = 8  # u1 u2 u3 d1 d2 d3 nu e
Q = sp.diag(*([sp.Rational(2, 3)] * 3 + [-sp.Rational(1, 3)] * 3 + [0, -1]))
T3 = sp.diag(*([sp.Rational(1, 2)] * 3 + [-sp.Rational(1, 2)] * 3 + [sp.Rational(1, 2), -sp.Rational(1, 2)]))
pauli = {1: sp.Matrix([[0, 1], [1, 0]]), 2: sp.Matrix([[0, -sp.I], [sp.I, 0]])}
def wgen(k):
    M = sp.zeros(N)
    for (u, d) in [(0, 3), (1, 4), (2, 5), (6, 7)]:
        for (i, a), (j, bb) in itertools.product([(0, u), (1, d)], repeat=2):
            M[a, bb] = pauli[k][i, j] / 2
    return M
def gm(k):
    L = sp.zeros(3)
    tab = {1: [(0, 1, 1), (1, 0, 1)], 2: [(0, 1, -sp.I), (1, 0, sp.I)], 3: [(0, 0, 1), (1, 1, -1)],
           4: [(0, 2, 1), (2, 0, 1)], 5: [(0, 2, -sp.I), (2, 0, sp.I)], 6: [(1, 2, 1), (2, 1, 1)],
           7: [(1, 2, -sp.I), (2, 1, sp.I)]}
    if k == 8:
        L = sp.diag(1, 1, -2) / sp.sqrt(3)
    else:
        for i, j, v in tab[k]:
            L[i, j] = v
    M = sp.zeros(N)
    M[0:3, 0:3] = L / 2
    M[3:6, 3:6] = L / 2
    return M
Z8 = sp.zeros(N)
def bosons(c_s, c_g, c_z, xis):
    B = {}
    for k in range(1, 9):
        B['G%d' % k] = dict(L=gs * gm(k), R=gs * gm(k), H=c_s * gs * gm(k), xi=xis[0])
    for k in (1, 2):
        B['W%d' % k] = dict(L=g * wgen(k), R=Z8, H=Z8, xi=xis[1])
    B['Z'] = dict(L=(g / cw) * (T3 - sw**2 * Q), R=-(g / cw) * sw**2 * Q, H=-c_z * e * (sw / cw) * Q, xi=xis[2])
    B['A'] = dict(L=e * Q, R=e * Q, H=c_g * e * Q, xi=xis[3])
    return B
names = ['G%d' % k for k in range(1, 9)] + ['W1', 'W2', 'Z', 'A']
B0 = bosons(0, 0, 0, (1, 1, 1, 1))
# structure constants from [T^a,T^b] = i f^{abc} T^c on T_L (+) T_R, solved with the Gram matrix
def stack(a):
    return list(B0[a]['L']) + list(B0[a]['R'])
Vm = sp.Matrix([stack(a) for a in names]).T        # (2*64) x 12
Gram = sp.simplify(Vm.H * Vm)
Ginv = sp.simplify(Gram.inv())
f = {}
for a, b in itertools.combinations(names, 2):
    comm = [x for x in (list(B0[a]['L'] * B0[b]['L'] - B0[b]['L'] * B0[a]['L']) + list(B0[a]['R'] * B0[b]['R'] - B0[b]['R'] * B0[a]['R']))]
    rhs = sp.Matrix(comm) / sp.I
    coef = sp.simplify(Ginv * (Vm.H * rhs))
    recon = sp.simplify(Vm * coef - rhs)
    assert recon == sp.zeros(*recon.shape), (a, b)
    for c, v in zip(names, coef):
        v = sp.simplify(v)
        if v != 0:
            f[(a, b, c)] = v
            f[(b, a, c)] = -v
def F(a, b, c):
    return f.get((a, b, c), 0)
ok(sp.simplify(F('W1', 'W2', 'Z') - g * cw) == 0 and sp.simplify(F('W1', 'W2', 'A') - e) == 0, 'f^{W1W2Z} = g c_W, f^{W1W2A} = e from commutators')
for (a, b, c), v in list(f.items()):
    assert sp.simplify(v + F(a, c, b)) == 0, 'f not totally antisymmetric in this basis'

def word(expr, mats):
    """expr polynomial in tags (one tag per position), mats: dict tag->matrix, order of positions given by tag name."""
    expr = sp.expand(expr)
    res = sp.zeros(N)
    order = ['l3', 'r3', 'h3', 'la', 'ra', 'l2', 'r2', 'h2', 'l1', 'r1', 'h1']
    for term in sp.Add.make_args(expr):
        c, M = term, sp.eye(N)
        fac = [s for s in term.free_symbols if str(s) in order]
        fac.sort(key=lambda s: order.index(str(s)) // 3 if str(s) not in ('la', 'ra') else 1.5)
        pos = {'3': 0, 'a': 1, '2': 2, '1': 3}
        fac.sort(key=lambda s: pos[str(s)[1]])
        for s in fac:
            c = c / s
            M = M * mats[str(s)]
        res += c * M
    return res

def assemble(B, gauge='conv'):
    """returns sigma[X], G[X][a], dOm[X][a] (BMHV - NDR, finite)"""
    out = {}
    for X in 'LR':
        sig = sp.zeros(N)
        for b in names:
            bb = B[b]
            m = {'l2': bb['L'], 'r2': bb['R'], 'h2': bb['H'], 'l1': bb['L'], 'r1': bb['R'], 'h1': bb['H']}
            sig += word(blocks['se' + X].subs(xb, bb['xi']), m)
        G, Om = {}, {}
        for a in ['W1', 'W2', 'Z', 'A', 'G1', 'G8']:
            Ga = sp.zeros(N)
            for b in names:
                bb = B[b]
                m = {'l3': bb['L'], 'r3': bb['R'], 'h3': bb['H'], 'l1': bb['L'], 'r1': bb['R'], 'h1': bb['H'],
                     'la': B[a]['L'], 'ra': B[a]['R']}
                Ga += word(blocks['ab' + X].subs(xb, bb['xi']), m)
            for b in names:
                for c in names:
                    fv = F(a, b, c)
                    if fv == 0:
                        continue
                    m = {'l2': B[b]['L'], 'r2': B[b]['R'], 'h2': B[b]['H'], 'l1': B[c]['L'], 'r1': B[c]['R'], 'h1': B[c]['H']}
                    blk = blocks[('tc' if gauge == 'conv' else 'tf') + X].subs({xb: B[b]['xi'], xc: B[c]['xi']})
                    Ga += fv * word(blk, m)
            G[a] = Ga.applyfunc(sp.expand)
            Oa = sp.zeros(N)
            for d in names:
                for b in names:
                    fv = F(d, b, a)
                    if fv == 0:
                        continue
                    m = {'l2': B[d]['L'], 'r2': B[d]['R'], 'h2': B[d]['H'], 'l1': B[b]['L'], 'r1': B[b]['R'], 'h1': B[b]['H']}
                    Oa += -sp.I * fv * word(blocks['af' + X].subs(xb, B[b]['xi']), m)
            Om[a] = Oa.applyfunc(sp.expand)
        out[X] = (sig.applyfunc(sp.expand), G, Om)
    return out

def onshell(sig, Ga, Ta):
    return (Ga - (sig * Ta + Ta * sig) / 2).applyfunc(sp.expand)

def e16(B, X):
    """E16 (trackJ6_electroweak.tex eqs. x, y, ct), xi -> xi_b inside the b sums; returns K_X and G^a_X"""
    Y = 'L' if X == 'L' else 'R'
    Yb = 'R' if X == 'L' else 'L'
    kap = sp.zeros(N)
    for b in names:
        bb = B[b]
        x_ = bb['xi']
        kap += -(2 + x_) / 3 * bb['H'] * bb['H'] + (1 - x_) / 6 * (bb[Y] * bb['H'] + bb['H'] * bb[Y])
    K = -kap
    G = {}
    for a in ['W1', 'W2', 'Z', 'A', 'G1', 'G8']:
        dT = (B[a]['R'] - B[a]['L']) * (1 if X == 'L' else -1)
        y = sp.zeros(N)
        for b in names:
            bb = B[b]
            x_ = bb['xi']
            W = bb['H'] * B[a][Y] - B[a][Yb] * bb['H'] + sp.I * sum((F(a, b, c) * B[c]['H'] for c in names), sp.zeros(N))
            y += (-(2 + x_) / 3 * bb['H'] * W + (1 - x_) / 6 * bb[Y] * W + (5 + x_) / 6 * bb[Y] * dT * bb[Y]
                  + (1 - x_) / 6 * (bb['H'] * dT * bb['H'] + 2 * bb[Y] * dT * bb['H'] + bb['H'] * dT * bb[Y]))
        G[a] = (K * B[a][Y] + y).applyfunc(sp.expand)
    return K.applyfunc(sp.expand), G

def ent(M, i, j):
    return sp.simplify(M[i, j])
UD, NE = (0, 3), (6, 7)
schemes = {'S0': (0, 0, 0), 'S1': (1, 0, 0), 'S2': (1, 1, 0), 'S3': (1, 1, 1)}
pt = {sw: sp.Rational(2, 7)}

print('\n=== (1) antifield vertex: dOmega = (i/2) sum xi_b f^{dba} T^d (That^b - T^b) [worker eq. dOmega] ===')
xis4 = (xG, xW, xZ, xA)
for sname, (a1, a2, a3) in schemes.items():
    B = bosons(a1, a2, a3, xis4)
    res = assemble(B, 'conv')
    good = True
    for X in 'LR':
        for a in ['W1', 'W2', 'Z', 'A', 'G1', 'G8']:
            pred = sp.zeros(N)
            for d in names:
                for b in names:
                    fv = F(d, b, a)
                    if fv:
                        pred += sp.I / 2 * B[b]['xi'] * fv * B[d][X] * (B[b]['H'] - B[b][X])
            good &= (res[X][2][a] - pred).applyfunc(sp.simplify) == sp.zeros(N)
    ok(good, '%s: own antifield vertex = worker formula, L and R, a in W1,W2,Z,A,G1,G8, four separate xi' % sname)
    if sname == 'S0':
        RES0 = res
Bc = bosons(0, 0, 0, (xi, xi, xi, xi))
resc = assemble(Bc, 'conv')
Om_W = sp.simplify(resc['L'][2]['W1'][UD] / Bc['W1']['L'][UD])
Om_G = sp.simplify(resc['L'][2]['G1'][0, 1] / Bc['G1']['L'][0, 1])
print('  S0 common xi: dOmega^W_L / tree =', Om_W, ';  dOmega^G / tree =', Om_G)
ok(sp.simplify(Om_W - xi / 4 * 2 * g**2) == 0 and sp.simplify(Om_G - xi / 4 * 3 * gs**2) == 0,
   'S0: dOmega = +xi/4 C_2(G) T (W: C_A g^2 = 2 g^2, gluon 3 g_s^2) = -(BM 2004.14398 source ct -xi C_2(G)/4)')
OZ = sp.simplify(resc['L'][2]['Z'][0, 0]); OA = sp.simplify(resc['L'][2]['A'][0, 0])
print('  S0 common xi: dOmega^Z_L[u,u] =', OZ, ', dOmega^A_L[u,u] =', OA, ', dOmega^A_R =', sp.simplify(resc['R'][2]['A'][0, 0]))

print('\n=== (2) conventional vs background-field on-shell vertex v = G - 1/2{sigma,T}, common xi ===')
for sname, (a1, a2, a3) in schemes.items():
    B = bosons(a1, a2, a3, (xi, xi, xi, xi))
    rc_ = assemble(B, 'conv')
    rf_ = assemble(B, 'bf')
    good_bf = True
    for X in 'LR':
        K, Ge = e16(B, X)
        sig = rc_[X][0]
        for a in ['W1', 'W2', 'Z', 'A', 'G1', 'G8']:
            # restoring counterterm (matching) has on-shell part  v_ct = -onshell(sig_reg, G_reg)
            vbf = -onshell(sig, rf_[X][1][a], B[a][X])
            ve16 = onshell(K, Ge[a], B[a][X])
            good_bf &= (vbf - ve16).applyfunc(sp.simplify) == sp.zeros(N)
    ok(good_bf, '%s: BF gauge, own blocks: -[G_reg^BF - 1/2{sigma_reg,T}] = E16 on-shell vertex, all a, L/R (E16 re-derived)' % sname)
    vcW = sp.simplify((-onshell(rc_['L'][0], rc_['L'][1]['W1'], B['W1']['L']))[UD] / B['W1']['L'][UD])
    vcWl = sp.simplify((-onshell(rc_['L'][0], rc_['L'][1]['W1'], B['W1']['L']))[NE] / B['W1']['L'][NE])
    K, Ge = e16(B, 'L')
    veW = sp.simplify(onshell(K, Ge['W1'], B['W1']['L'])[UD] / B['W1']['L'][UD])
    veWl = sp.simplify(onshell(K, Ge['W1'], B['W1']['L'])[NE] / B['W1']['L'][NE])
    print('  %s  W_L ud: v_conv = %s ;  v_E16 = %s ;  v_conv - v_E16 = %s' % (sname, sp.factor(vcW), sp.factor(veW), sp.factor(sp.simplify(vcW - veW))))
    print('  %s  W_L nue: v_conv - v_E16 = %s' % (sname, sp.factor(sp.simplify(vcWl - veWl))))
    vcWR = sp.simplify((-onshell(rc_['R'][0], rc_['R'][1]['W1'], B['W1']['R']))[UD])
    KR, GeR = e16(B, 'R')
    print('  %s  W_R ud: v_conv - v_E16 = %s' % (sname, sp.simplify(vcWR - onshell(KR, GeR['W1'], B['W1']['R'])[UD])))
    if sname == 'S0':
        tw2 = sw**2 / cw**2
        ksw = -(5 + xi) / 6 * (sp.Rational(3, 4) * g**2 + g**2 * tw2 / 36 + sp.Rational(4, 3) * gs**2)
        ok(sp.simplify(vcW - ksw) == 0, 'S0 W_L ud: v_conv = -(5+xi)/6 [3/4 g^2 + g\'^2/36 + 4/3 g_s^2] = BM/KSW C_2(F) form')
        ok(sp.simplify(vcW - veW + (5 + xi) / 6 * g**2) == 0, 'S0: v_conv - v_E16 = -(5+xi)/6 g^2 = -(5+xi)/6 g^2 C_A/2 (the E16/KSW difference)')
    for a in ['Z', 'A']:
        dz = (-onshell(rc_['L'][0], rc_['L'][1][a], B[a]['L'])) - onshell(K, Ge[a], B[a]['L'])
        print('  %s  %s_L: v_conv - v_E16 diag =' % (sname, a), [sp.factor(sp.simplify(dz[i, i])) for i in (0, 3, 6, 7)])

print('\n=== (3) E19 residue recomputed: Delta = v_E16(xi_b) - v_conv(xi_b), W_L, separate xi ===')
for sname, (a1, a2, a3) in schemes.items():
    B = bosons(a1, a2, a3, xis4)
    rc_ = assemble(B, 'conv')
    K, Ge = e16(B, 'L')
    d = (onshell(K, Ge['W1'], B['W1']['L']) + onshell(rc_['L'][0], rc_['L'][1]['W1'], B['W1']['L']))
    dq = sp.factor(sp.simplify(d[UD] / B['W1']['L'][UD]))
    dl = sp.factor(sp.simplify(d[NE] / B['W1']['L'][NE]))
    print('  %s: quark %s ; lepton %s ; q - l = %s' % (sname, dq, dl, sp.factor(sp.simplify(dq - dl))))
    KR, GeR = e16(B, 'R')
    dR = (onshell(KR, GeR['W1'], B['W1']['R']) + onshell(rc_['R'][0], rc_['R'][1]['W1'], B['W1']['R']))
    print('       right-handed ud entry:', sp.simplify(dR[UD]))
    if sname in ('S0', 'S1'):
        ok(sp.simplify(dq - g**2 * (10 + xW + xZ + sw**2 * (xA - xZ)) / 12) == 0 and sp.simplify(dq - dl) == 0,
           '%s: universal g^2(10+xi_W+xi_Z+s^2(xi_A-xi_Z))/12 = E19' % sname)
    if sname == 'S2':
        ok(sp.simplify(dq - dl - e**2 * (xA - xW) / 9) == 0, 'S2: q - l = e^2(xi_A - xi_W)/9 = E19')
    if sname == 'S3':
        ok(sp.simplify(dq - dl - e**2 * (xA - xZ) / 9) == 0, 'S3: q - l = e^2(xi_A - xi_Z)/9 = E19')
    if sname == 'S2':
        Bc2 = bosons(1, 1, 0, (xi, xi, xi, xi)); r2c = assemble(Bc2, 'conv'); K2, G2 = e16(Bc2, 'L')
        d2 = onshell(K2, G2['W1'], Bc2['W1']['L']) + onshell(r2c['L'][0], r2c['L'][1]['W1'], Bc2['W1']['L'])
        print('       S2 common xi universal?', sp.factor(sp.simplify(d2[UD] / Bc2['W1']['L'][UD])), '|', sp.factor(sp.simplify(d2[NE] / Bc2['W1']['L'][NE])))

print('\n=== (4) worker unequal-xi statements ===')
B = bosons(0, 0, 0, xis4)
rc_ = assemble(B, 'conv')
K, Ge = e16(B, 'L')
st = (K + rc_['L'][0]).applyfunc(sp.simplify)
print('  S0 sigma_tot = K_E16(xi_b) + sigma_reg on (nu,e):', sp.factor(st[6, 6]), '|', sp.factor(st[7, 7]))
ok(sp.simplify(st[6, 6] - st[7, 7] + sp.Rational(2, 3) * e**2 * (xA - xZ)) == 0, 'sigma_nu - sigma_e = -(2/3) e^2 (xi_A - xi_Z)')
# worker's counterterm: Omega = -dOm + 1/2[T,sigma_tot], G = 1/2{sigma_tot,T} - G_reg  -> check omega_tot cocycle
good = True
for X in 'LR':
    KX, GX = e16(B, X)
    stX = (KX + rc_[X][0])
    om = {a: (rc_[X][2][a] + (-rc_[X][2][a] + (B[a][X] * stX - stX * B[a][X]) / 2)) for a in ['W1', 'W2', 'Z', 'A']}
    for a, b in itertools.combinations(['W1', 'W2', 'Z', 'A'], 2):
        cyc = om[a] * B[b][X] - B[b][X] * om[a] + B[a][X] * om[b] - om[b] * B[a][X] - sp.I * sum((F(a, b, c) * om[c] for c in ['W1', 'W2', 'Z', 'A']), sp.zeros(N))
        good &= cyc.applyfunc(sp.simplify) == sp.zeros(N)
ok(good, 'omega_tot = 1/2[T,sigma_tot] satisfies the cocycle condition (it is [T, h], h = -sigma_tot/2): automatic')
print('\nFAILS:', ok.fails)
