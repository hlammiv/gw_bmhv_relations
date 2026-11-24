"""Referee J6b (own code; does not import worker modules).
Assembly of the on-shell q=0 charged-current amplitude, BMHV minus NDR, with the E16/E17 counterterm.

Blocks from r1_blocks.out (own FORM).  Fermion basis (different ordering from the worker):
   (e, nu, d_1, d_2, d_3, u_1, u_2, u_3)
Structure constants are NOT typed in: they are solved from [T^a, T^b] = i f^{abc} T^c on T_L (+) T_R.
Two boson bases: gauge basis (G1..8, W1, W2, W3, B) for common xi, mass basis (.., W1, W2, Z, A) for separate xi.

Amplitude (derived in the referee report):
   Delta^a_X = sum_b dV_X[b; T^a] + i sum_{bc} f^{abc} dT_X[c ... b] + 1/2 {sum_b dS_X[b], T^a_X}
             + y^a_X + 1/2 [K_X, T^a_X],        16pi^2 K_X = -kappa_X     (all in units 1/16pi^2)
"""
import itertools
import sympy as sp

def grab(fn, names):
    txt = open(fn).read()
    out = {}
    for nm in names:
        body = txt.split('   %s =' % nm)[-1].split(';')[0]
        out[nm] = sp.expand(sp.sympify(body.replace('\n', ' ')))
    return out

L1, R1, H1, L2, R2, H2, aL, aR, xb, xc = sp.symbols('L1 R1 H1 L2 R2 H2 aL aR xb xc')
F = grab('r1_blocks.out', ['dSL', 'dSR', 'dVL', 'dVR', 'dCL', 'dCR', 'dFL', 'dFR'])

g, gs, sw = sp.symbols('g g_s s_W', positive=True)
cw = sp.sqrt(1 - sw**2)
e = g * sw
gp = g * sw / cw          # hypercharge coupling g'
xi = sp.Symbol('xi')
cs, cg, cz = sp.symbols('c_s c_gamma c_Z')
xg, xW, xZ, xA = sp.symbols('xi_g xi_W xi_Z xi_A')

N = 8
E, NU = 0, 1
D = [2, 3, 4]
U = [5, 6, 7]
Z8 = sp.zeros(N, N)
# quantum numbers
T3L = sp.diag(-sp.Rational(1, 2), sp.Rational(1, 2), *([-sp.Rational(1, 2)] * 3), *([sp.Rational(1, 2)] * 3))
Qm = sp.diag(-1, 0, *([-sp.Rational(1, 3)] * 3), *([sp.Rational(2, 3)] * 3))
YL = Qm - T3L
YR = Qm
def isospin(k):
    M = sp.zeros(N, N)
    s = {1: sp.Matrix([[0, 1], [1, 0]]), 2: sp.Matrix([[0, -sp.I], [sp.I, 0]]), 3: sp.Matrix([[1, 0], [0, -1]])}[k]
    # doublets (upper, lower) = (nu, e), (u_i, d_i)
    for up, lo in [(NU, E)] + list(zip(U, D)):
        M[up, up], M[up, lo], M[lo, up], M[lo, lo] = s[0, 0], s[0, 1], s[1, 0], s[1, 1]
    return M / 2
gm = [None,
      sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]), sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]),
      sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]), sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
      sp.Matrix([[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]]), sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
      sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]]), sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3)]
def colour(k):
    M = sp.zeros(N, N)
    for blk in (D, U):
        for i, a in enumerate(blk):
            for j, b in enumerate(blk):
                M[a, b] = gm[k][i, j] / 2
    return M
assert sp.simplify(T3L + YL - Qm) == Z8

def bosons(sc, basis, xis):
    """returns ordered list of (name, TL, TR, TH, xi_b, family)"""
    B = []
    for k in range(1, 9):
        t = gs * colour(k)
        B.append(('G%d' % k, t, t, sc['cs'] * t, xis['g'], 'gluon'))
    for k in (1, 2):
        B.append(('W%d' % k, g * isospin(k), Z8, Z8, xis['W'], 'W'))
    THZ = -sc['cz'] * e * (sw / cw) * Qm
    THA = sc['cg'] * e * Qm
    TZL = cw * g * isospin(3) - sw * gp * YL
    TZR = -sw * gp * YR
    TAL = sw * g * isospin(3) + cw * gp * YL
    TAR = cw * gp * YR
    assert sp.simplify(TAL - e * Qm) == Z8 and sp.simplify(TAR - e * Qm) == Z8
    if basis == 'mass':
        B.append(('Z', TZL, TZR, THZ, xis['Z'], 'Z'))
        B.append(('A', TAL, TAR, THA, xis['A'], 'photon'))
    else:  # gauge basis, rotate back (requires xi_Z = xi_A)
        assert xis['Z'] == xis['A']
        B.append(('W3', sp.simplify(cw * TZL + sw * TAL), sp.simplify(cw * TZR + sw * TAR), sp.simplify(cw * THZ + sw * THA), xis['Z'], 'W3'))
        B.append(('B', sp.simplify(-sw * TZL + cw * TAL), sp.simplify(-sw * TZR + cw * TAR), sp.simplify(-sw * THZ + cw * THA), xis['Z'], 'B'))
    return B

def structure_constants(B):
    """solve [T^a,T^b] = i f^{abc} T^c on T_L (+) T_R"""
    n = len(B)
    vec = [sp.Matrix.vstack(b[1].reshape(N * N, 1), b[2].reshape(N * N, 1)) for b in B]
    Mbig = sp.Matrix.hstack(*vec)
    f = {}
    for i in range(n):
        for j in range(i + 1, n):
            C = []
            for X in (1, 2):
                C.append((B[i][X] * B[j][X] - B[j][X] * B[i][X]).reshape(N * N, 1))
            rhs = sp.Matrix.vstack(*C) / sp.I
            if rhs == sp.zeros(2 * N * N, 1):
                continue
            # least squares exact solve: rows with nonzero entries
            sol = (Mbig.T * Mbig).LUsolve(Mbig.T * rhs)
            sol = sol.applyfunc(sp.simplify)
            assert (Mbig * sol - rhs).applyfunc(sp.simplify) == sp.zeros(2 * N * N, 1), (B[i][0], B[j][0])
            for k in range(n):
                if sol[k] != 0:
                    f[(i, j, k)] = sol[k]
                    f[(j, i, k)] = -sol[k]
    return f

def word(expr, M1, M2, Ma=None):
    """matrix of a tag polynomial: (vertex 2) [external] (vertex 1)"""
    res = Z8
    P = sp.Poly(expr, L1, R1, H1, L2, R2, H2, aL, aR)
    for mon, co in P.terms():
        d = dict(zip(P.gens, mon))
        m1 = [M1[i] for i, s in enumerate((L1, R1, H1)) if d[s]]
        m2 = [M2[i] for i, s in enumerate((L2, R2, H2)) if d[s]]
        ma = [Ma[i] for i, s in enumerate((aL, aR)) if d[s]] if Ma else [sp.eye(N)]
        assert len(m1) == 1 and len(m2) == 1 and len(ma) == 1
        res = res + co * m2[0] * ma[0] * m1[0]
    return res

def e16(B, f, ia, X):
    """kappa_X and y^a_X from eqs. (x),(y) of trackJ6_electroweak.tex, xi -> xi_b inside the sum."""
    TLa, TRa = B[ia][1], B[ia][2]
    dTa = TRa - TLa
    kap, y = Z8, Z8
    n = len(B)
    for ib in range(n):
        _, bL, bR, bH, x_, _ = B[ib]
        fH = sp.I * sum((f.get((ia, ib, ic), 0) * B[ic][3] for ic in range(n)), Z8)
        if X == 'L':
            T = bL
            Wab = bH * TLa - TRa * bH + fH
            dd = dTa
        else:
            T = bR
            Wab = bH * TRa - TLa * bH + fH
            dd = -dTa
        kap += -(2 + x_) / 3 * bH * bH + (1 - x_) / 6 * (T * bH + bH * T)
        y += (-(2 + x_) / 3 * bH * Wab + (1 - x_) / 6 * T * Wab + (5 + x_) / 6 * T * dd * T
              + (1 - x_) / 6 * (bH * dd * bH + 2 * T * dd * bH + bH * dd * T))
    return kap, y

def amplitude(B, f, ia, X, gauge, ksw=False):
    n = len(B)
    Ta = B[ia][1] if X == 'L' else B[ia][2]
    parts = {}
    def add(k, M):
        parts[k] = parts.get(k, Z8) + M
    dV, dS = F['dV' + X], F['dS' + X]
    dT = F[('dF' if gauge == 'BF' else 'dC') + X]
    for ib in range(n):
        nm, bL, bR, bH, x_, fam = B[ib]
        M = (bL, bR, bH)
        add('V:' + fam, word(dV.subs(xb, x_), M, M, (B[ia][1], B[ia][2])))
        S = word(dS.subs(xb, x_), M, M)
        add('S:' + fam, (S * Ta + Ta * S) / 2)
    for ib in range(n):
        for ic in range(n):
            fv = f.get((ia, ib, ic), 0)
            if fv == 0:
                continue
            Mb = B[ib][1:4]
            Mc = B[ic][1:4]
            add('T:' + '-'.join(sorted([B[ib][5], B[ic][5]])), sp.I * fv * word(dT.subs({xb: B[ib][4], xc: B[ic][4]}), Mb, Mc))
    kap, y = e16(B, f, ia, X)
    K = -kap
    add('CT:y', y)
    add('CT:K', (K * Ta - Ta * K) / 2)
    if ksw and X == 'L':
        # KSW-type SU(2) coefficient: y -> y - (5+xi)/6 * (sum_{bc} f^{abc} f^{abc})/2 * T_L^a
        cas = sum((f.get((ia, ib, ic), 0)**2 for ib in range(n) for ic in range(n)), 0)
        add('CT:KSW', -(5 + xi) / 6 * cas / 2 * Ta)
    return parts

def S(v):
    return sp.factor(sp.simplify(sp.expand(v)))

schemes = {'S0': dict(cs=0, cg=0, cz=0), 'S1': dict(cs=1, cg=0, cz=0), 'S2': dict(cs=1, cg=1, cz=0),
           'S3': dict(cs=1, cg=1, cz=1), 'gen': dict(cs=cs, cg=cg, cz=cz)}

def analyse(B, f, gauge, label, ksw=False, show=False, ia_name='W1'):
    ia = [b[0] for b in B].index(ia_name)
    out = {}
    for X in ('L', 'R'):
        P = amplitude(B, f, ia, X, gauge, ksw)
        tot = sum(P.values(), Z8).applyfunc(S)
        TaL = B[ia][1]
        tree = TaL[U[0], D[0]]
        q = S(tot[U[0], D[0]] / tree)
        l = S(tot[NU, E] / tree)
        # is tot proportional to T^a_L (universal) ?
        resid = (tot - q * TaL).applyfunc(S)
        univ = resid == Z8
        out[X] = (q, l)
        print('  %-28s %s: ubar W d/tree = %s ; nubar W e/tree = %s ; q-l = %s ; Delta = c*T_L^a: %s'
              % (label, X, q, l, S(q - l), univ))
        if show:
            for k in sorted(P):
                pq = S(P[k][U[0], D[0]] / tree)
                pl = S(P[k][NU, E] / tree)
                if pq != 0 or pl != 0:
                    print('        %-18s q: %-55s l: %s' % (k, pq, pl))
    return out

if __name__ == '__main__':
    common = dict(g=xi, W=xi, Z=xi, A=xi)
    print('=== gauge basis (G, W1, W2, W3, B), common xi ===')
    res = {}
    for sn, sc in schemes.items():
        B = bosons(sc, 'gauge', common)
        f = structure_constants(B)
        if sn == 'S0':
            nz = sorted(set((B[i][0], B[j][0], B[k][0], sp.simplify(v)) for (i, j, k), v in f.items() if i < j and not B[i][0].startswith('G')))
            print('  solved electroweak f^{abc}:', nz)
        for gauge in ('BF', 'conv'):
            res[(sn, gauge)] = analyse(B, f, gauge, '%s %s' % (gauge, sn), show=(sn in ('S1', 'S2') and gauge == 'BF'))
        if sn in ('S0', 'S1', 'S3', 'S2', 'gen'):
            res[(sn, 'convKSW')] = analyse(B, f, 'conv', 'conv+KSW %s' % sn, ksw=True)
    print('\n=== W2 direction (BF, gen) ===')
    B = bosons(schemes['gen'], 'gauge', common)
    f = structure_constants(B)
    analyse(B, f, 'BF', 'BF gen W2', ia_name='W2')
    print('\n=== mass basis, common xi (must equal gauge basis) ===')
    for sn in ('S1', 'S2'):
        B = bosons(schemes[sn], 'mass', common)
        f = structure_constants(B)
        for gauge in ('BF', 'conv'):
            analyse(B, f, gauge, 'mass %s %s' % (gauge, sn), show=(sn == 'S2' and gauge == 'BF'))
    print('\n=== mass basis, separate xi_g, xi_W, xi_Z, xi_A, conventional vertex, E16 with xi -> xi_b ===')
    sep = dict(g=xg, W=xW, Z=xZ, A=xA)
    for sn in ('S0', 'S1', 'S2', 'S3', 'gen'):
        B = bosons(schemes[sn], 'mass', sep)
        f = structure_constants(B)
        o = analyse(B, f, 'conv', 'conv4 %s' % sn)
        o2 = analyse(B, f, 'BF', 'BF4 %s' % sn)
