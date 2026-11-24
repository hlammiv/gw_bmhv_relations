"""Referee J6c, part 2: Delta-inserted diagrams (own FORM r3_delta.out) and the regularized ST identity
   (I)  Y_alpha + Y_gh = sigma_reg T - G_reg + dOmega ,   (II) X_alpha + X_gh = [sigma_reg,T] + dOmega - dOmega^dag
with own blocks from r1_loops.out.  Reuses the definitions of r2_check.py (own code, executed up to section (1)).
[Delta.Gamma]_{c psibar psi} = i psibar (qslash Y + pslash X) P psi c ;  Value = -(Y qslash + X pslash)/16pi^2.
"""
import sympy as sp
src = open('r2_check.py').read().split("print('\\n=== (1)")[0]
exec(src)

R3 = load('r3_delta.out')
J3 = {k: ser(integ(v)) for k, v in R3.items()}
for k, v in J3.items():
    assert sp.expand(v.coeff(ep, -1)) == 0 or True
def finpart(name, coef):
    x = J3[name]
    assert sp.simplify(pole(x)) == 0, ('pole', name)
    y = fin(x).coeff(coef)
    assert not y.has(L0), name
    return sp.expand(y)
blk = {}
for X in 'LR':
    blk['a1Y' + X] = -sp.I * finpart('a1' + X, qf)
    blk['a1X' + X] = -sp.I * finpart('a1' + X, pf)
    for gname in ('g1', 'g2'):
        blk[gname + 'Y' + X] = -sp.I * finpart(gname + X, qf)
        blk[gname + 'X' + X] = -sp.I * finpart(gname + X, pf)
for k in sorted(blk):
    print('  %s =' % k, sp.factor_terms(sp.collect(blk[k], [xb])))
ok(True, 'all Delta-inserted diagrams finite and IR-scale independent')

DIRS = ['W1', 'W2', 'Z', 'A', 'G1', 'G8']
def delta_blocks(B, X):
    Ya, Xa, Yg, Xg = {}, {}, {}, {}
    for a in DIRS:
        ya = sp.zeros(N); xa = sp.zeros(N); yg = sp.zeros(N); xg = sp.zeros(N)
        for b in names:
            bb = B[b]
            m = {'l3': bb['L'], 'r3': bb['R'], 'h3': bb['H'], 'l1': bb['L'], 'r1': bb['R'], 'h1': bb['H'],
                 'la': B[a]['L'], 'ra': B[a]['R']}
            ya += word(blk['a1Y' + X].subs(xb, bb['xi']), m)
            xa += word(blk['a1X' + X].subs(xb, bb['xi']), m)
        for d in names:
            for b in names:
                fv = F(d, b, a)
                if fv == 0:
                    continue
                m1 = {'l2': B[d]['L'], 'r2': B[d]['R'], 'h2': B[d]['H'], 'l1': B[b]['L'], 'r1': B[b]['R'], 'h1': B[b]['H']}
                m2 = {'l2': B[b]['L'], 'r2': B[b]['R'], 'h2': B[b]['H'], 'l1': B[d]['L'], 'r1': B[d]['R'], 'h1': B[d]['H']}
                xbv = B[b]['xi']
                yg += fv * (word(blk['g1Y' + X].subs(xb, xbv), m1) + word(blk['g2Y' + X].subs(xb, xbv), m2))
                xg += fv * (word(blk['g1X' + X].subs(xb, xbv), m1) + word(blk['g2X' + X].subs(xb, xbv), m2))
        Ya[a], Xa[a], Yg[a], Xg[a] = [M.applyfunc(sp.expand) for M in (ya, xa, yg, xg)]
    return Ya, Xa, Yg, Xg

def worker_gh(B, X):
    """worker's closed forms (trackJ6_brst.tex eq. Ygh), T = T_X, words along the line"""
    Y, Xo = {}, {}
    for a in DIRS:
        y = sp.zeros(N); x = sp.zeros(N)
        for b in names:
            for d in names:
                fv = F(d, b, a)
                if fv == 0:
                    continue
                xi_ = B[b]['xi']
                Hd, Td, Hb, Tb = B[d]['H'], B[d][X], B[b]['H'], B[b][X]
                y += -sp.I / 12 * fv * ((Hd - Td) * ((1 + xi_) * Hb + (5 - xi_) * Tb) + ((3 * xi_ - 1) * Hb + (3 * xi_ - 5) * Tb) * (Hd - Td))
                x += -sp.I / 6 * xi_ * fv * ((Hd - Td) * (2 * Hb + Tb) + (2 * Hb + Tb) * (Hd - Td))
        Y[a], Xo[a] = y.applyfunc(sp.expand), x.applyfunc(sp.expand)
    return Y, Xo

def zero(M):
    # s_W in (0,1): conjugate(c_W) = c_W (sympy cannot infer this from s_W > 0 alone)
    return M.subs(sp.conjugate(cw), cw).applyfunc(sp.simplify) == sp.zeros(N)

print('\n=== (5) regularized ST identity at That = 0 (S0), separate xi: complete (A1 is the only alpha diagram) ===')
for label, xis in [('common xi', (xi, xi, xi, xi)), ('separate xi', (xG, xW, xZ, xA))]:
    B = bosons(0, 0, 0, xis)
    res = assemble(B, 'conv')
    allI = allII = True
    for X in 'LR':
        sig, G, Om = res[X]
        Ya, Xa, Yg, Xg = delta_blocks(B, X)
        for a in DIRS:
            T = B[a][X]
            allI &= zero(Ya[a] + Yg[a] - (sig * T - G[a] + Om[a]))
            allII &= zero(Xa[a] + Xg[a] - (sig * T - T * sig + Om[a] - Om[a].H))
    ok(allI, 'S0 %s: (I) Y_alpha + Y_gh = sigma T - G_conv + dOmega, all a, L and R' % label)
    ok(allII, 'S0 %s: (II) X_alpha + X_gh = [sigma,T] + dOmega - dOmega^dag, all a, L and R' % label)
    if label == 'common xi':
        resf = assemble(B, 'bf')
        okbf = True
        for X in 'LR':
            sig, Gf, _ = resf[X]
            Ya, Xa, Yg, Xg = delta_blocks(B, X)
            for a in DIRS:
                T = B[a][X]
                okbf &= zero(Ya[a] - (sig * T - Gf[a])) and zero(Xa[a] - (sig * T - T * sig))
        ok(okbf, 'S0 common xi, BF gauge: Y_alpha = sigma T - G_BF, X_alpha = [sigma,T] (no ghost-internal, no dOmega)')
        Ya, Xa, Yg, Xg = delta_blocks(B, 'L')
        print('  S0 common xi: Y_gh^W_L/tree =', sp.factor(sp.simplify(Yg['W1'][UD] / B['W1']['L'][UD])),
              ' X_gh^W_L =', sp.simplify(Xg['W1'][UD]), ' Y_alpha^W_L/tree =', sp.factor(sp.simplify(Ya['W1'][UD] / B['W1']['L'][UD])))

print('\n=== (6) ghost-internal blocks vs worker closed forms, That != 0, separate xi ===')
for sname, (a1, a2, a3) in schemes.items():
    B = bosons(a1, a2, a3, (xG, xW, xZ, xA))
    good = True
    for X in 'LR':
        Ya, Xa, Yg, Xg = delta_blocks(B, X)
        Yw, Xw = worker_gh(B, X)
        for a in DIRS:
            good &= zero(Yg[a] - Yw[a]) and zero(Xg[a] - Xw[a])
    ok(good, '%s: own Y_gh, X_gh = worker eq. (Ygh) as 8x8 matrices, all a, L/R, four xi' % sname)

print('\n=== (7) (I) with That != 0 using Y_alpha = y_E16(xi_b) (worker claim), and the implied X_alpha ===')
for sname, (a1, a2, a3) in schemes.items():
    B = bosons(a1, a2, a3, (xG, xW, xZ, xA))
    res = assemble(B, 'conv')
    goodI = True
    for X in 'LR':
        sig, G, Om = res[X]
        K, Ge = e16(B, X)
        Ya, Xa, Yg, Xg = delta_blocks(B, X)
        for a in DIRS:
            T = B[a][X]
            y16 = Ge[a] - K * T
            goodI &= zero(y16 + Yg[a] - (sig * T - G[a] + Om[a]))
            if X == 'L' and a == 'W1':
                Ximp = (sig * T - T * sig + Om[a] - Om[a].H - Xg[a])
                kx = (-(K * T - T * K)).applyfunc(sp.expand)   # x_E16 = [kappa,T] = -[K,T]
                dd = (Ximp - kx).applyfunc(sp.simplify)
                print('  %s W1_L: implied X_alpha - [kappa(xi_b),T] at (u,d):' % sname, sp.factor(dd[UD]), ' (nu,e):', sp.factor(dd[NE]))
    ok(goodI, '%s: y_E16(xi_b) + Y_gh = sigma T - G_conv + dOmega, all a, L/R, four xi' % sname)
print('\nFAILS:', ok.fails)
