"""Referee J3, check 1: direct d-dimensional BMHV one-loop currents minus the covariant current.

Method (independent of calc/trackJ3, no mode lemma, no heavy-mass Taylor expansion):
  * Full BMHV fermion loop: d-dim propagator S = -i kslash/k^2, kslash = kbar-slash + khat-slash,
    vertices gamma-bar_mu Q, Q = yR P_R + yL P_L, BMHV gamma5 (anticommutes with gamma-bar,
    commutes with gamma-hat).
  * Covariant current j_F = sum_chi of a *vector-like* DR Dirac loop of charge y_chi with
    gamma-bar_mu P_chi at the current vertex only (vector Ward identities on the legs hold exactly
    in DR, so this is a gauge-invariant regularization of the covariant current; unique for the odd
    part, unique up to c*d_nu F_{nu mu} for the even part).
  * Hat algebra: all propagators carry the same khat (external momenta 4D), so every trace depends
    on khat only through khat^2.  khat-slash X khat-slash = (-1)^{#gamma-bar in X} X khat^2, which is
    reproduced exactly by khat-slash -> kappa * g5 (g5 anticommutes with gamma-bar, commutes with Q).
    Odd powers of kappa integrate to zero.
  * Integration exactly in d = 4 - 2 eps: Feynman parameters, shift of kbar only, d-dim tensor
    reduction  <lbar^{2j}-tensor (lhat^2)^n>  =  sym(delta^j)/2^j * Gamma(n-eps)/Gamma(-eps) * (l^2)^{j+n}
    [Dirichlet], radial Gamma functions.  For n >= 1 the factor Gamma(n-eps)/Gamma(-eps) = O(eps)
    multiplies a UV pole, giving a finite local polynomial; the O(eps^0) limit is exact.
  * The kappa^0 part of (BMHV - j_F) is checked to vanish identically at integrand level, so the
    difference is purely the hat (rational) part: no 4D integral is needed and no limit is taken
    other than eps -> 0.
Kernel convention (as Track J / J3): j_mu = (1/r!) int K A..A, K summed over leg orderings,
K = (-1)^{r+1} int_k tr[g_mu Q0 ks_1 g_nu1 Q ks_2 ... g_nur Q ks_{r+1}] / prod k_i^2, units 1/(16 pi^2).
"""
import itertools, sys, time
from math import factorial
from sympy import QQ_I, QQ, ring, Symbol, Rational, I, expand, factor, simplify, LeviCivita

t0 = time.time()
names = ['l0', 'l1', 'l2', 'l3', 'kap', 'x1', 'x2', 'x3'] + [f'p{i}' for i in range(4)] + [f'q{i}' for i in range(4)] + [f'r{i}' for i in range(4)] + ['yR', 'yL']
R, *G = ring(','.join(names), QQ_I)
l = G[0:4]; kap = G[4]; xs = G[5:8]
p = G[8:12]; q = G[12:16]; rr = G[16:20]; yR, yL = G[20], G[21]
one = R(1); zero = R(0); iu = R(QQ_I(0, 1))

def M(rows):
    return [[R(c) if not hasattr(c, 'ring') else c for c in row] for row in rows]
def mm(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(4)), zero) for j in range(4)] for i in range(4)]
def ma(A, B):
    return [[A[i][j] + B[i][j] for j in range(4)] for i in range(4)]
def ms(s, A):
    return [[s * A[i][j] for j in range(4)] for i in range(4)]
def tr(A):
    return sum((A[i][i] for i in range(4)), zero)
Id = [[one if i == j else zero for j in range(4)] for i in range(4)]

# Euclidean hermitian gammas, Weyl basis, built independently: gamma_k = [[0,-i s_k],[i s_k,0]], gamma_4 = [[0,1],[1,0]]
sig = [ [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]] ]
def c2r(z):
    z = complex(z); return R(QQ_I(QQ(int(z.real)), QQ(int(z.imag))))
def blk(a, b):
    out = [[zero] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            out[i][j + 2] = c2r(a[i][j]); out[i + 2][j] = c2r(b[i][j])
    return out
gam = [blk([[-1j * s for s in row] for row in sig[k]], [[1j * s for s in row] for row in sig[k]]) for k in range(3)]
gam.append(blk([[1, 0], [0, 1]], [[1, 0], [0, 1]]))
g5 = mm(mm(gam[0], gam[1]), mm(gam[2], gam[3]))
for a in range(4):
    for b in range(4):
        assert ma(mm(gam[a], gam[b]), mm(gam[b], gam[a])) == ms(R(2 if a == b else 0), Id)
    assert ma(mm(gam[a], g5), mm(g5, gam[a])) == ms(zero, Id)
assert mm(g5, g5) == Id
assert tr(mm(g5, mm(mm(gam[0], gam[1]), mm(gam[2], gam[3])))) == R(4)
half = R(QQ_I(QQ(1, 2), 0))
PR = ms(half, ma(Id, g5)); PL = ms(half, ma(Id, ms(R(-1), g5)))
Qch = ma(ms(yR, PR), ms(yL, PL))

def slash(v):
    out = [[zero] * 4 for _ in range(4)]
    for a in range(4):
        out = ma(out, ms(v[a], gam[a]))
    return out

def dfact(n):
    o = 1
    while n > 1:
        o *= n; n -= 2
    return o

def simplex_int(poly, N):
    """integrate a polynomial in x1..x_{N-1} over the simplex sum x <= 1 (x_N = 1 - sum, eliminated)."""
    out = R(0)
    for exps, c in poly.terms():
        e = exps[5:5 + N - 1]
        assert all(v == 0 for v in exps[5 + N - 1:8])
        num = 1
        for v in e:
            num *= factorial(v)
        den = factorial(sum(e) + N - 1)
        mono = list(exps);
        for k in range(5, 8):
            mono[k] = 0
        out += R({tuple(mono): c}) * R(QQ_I(QQ(num, den), 0))
    return out

def reduce_loop(numer, N, Delta):
    """numer: polynomial in l (shifted loop momentum, 4D part), kap (=|khat|), x's, ext.  Returns the
    eps->0 limit of int d^dl/(2pi)^d numer/(l^2+Delta)^N * Gamma(N), in units 1/(16 pi^2), for the
    terms with kap^{2n}, n >= 1.  Raises if kap^0 terms are present (they would be non-local)."""
    out = R(0)
    for exps, c in numer.terms():
        le = exps[0:4]; ke = exps[4]
        if ke % 2 or any(v % 2 for v in le):
            continue
        n = ke // 2; j = sum(le) // 2; m = j + n
        if n == 0:
            raise ValueError('kappa^0 term survives in the difference: non-local piece')
        Mx = N - m - 2
        if Mx > 0:
            continue    # finite integral times O(eps)
        w = 1
        for v in le:
            w *= dfact(v - 1)
        # Gamma(n-eps)/Gamma(-eps) -> -eps (n-1)!;  Gamma(Mx+eps) -> (-1)^{-Mx}/((-Mx)! eps)
        coef = QQ(-w * factorial(n - 1) * (-1) ** (-Mx), 2 ** j * factorial(-Mx))
        mono = list(exps)
        for k in range(5):
            mono[k] = 0
        out += R({tuple(mono): c}) * R(QQ_I(coef, 0)) * (one if Mx == 0 else Delta ** (-Mx))
    return out

def kernel_diff(mu, nus, moms, Q0s, Qlegs, sign_list):
    """sum over orderings, (-1)^{r+1} * sum_s sign_s tr[g_mu Q0_s ks1 g_nu Qleg_s ks2 ...]; Feynman-reduced."""
    r = len(nus); N = r + 1
    total = R(0)
    for perm in itertools.permutations(range(r)):
        Ps = []
        for jj in range(r):
            P = [zero] * 4
            for ll in range(jj, r):
                P = [P[a] + moms[perm[ll]][a] for a in range(4)]
            Ps.append(P)
        Ps.append([zero] * 4)          # last propagator carries k
        # Feynman: denominators D_i = (k+P_i)^2, params x_1..x_{N-1}, x_N = 1 - sum
        xN = one - sum(xs[:N - 1], zero)
        X = list(xs[:N - 1]) + [xN]
        sv = [sum((X[i] * Ps[i][a] for i in range(N)), zero) for a in range(4)]
        P2 = [sum((Ps[i][a] ** 2 for a in range(4)), zero) for i in range(N)]
        Delta = sum((X[i] * P2[i] for i in range(N)), zero) - sum((sv[a] ** 2 for a in range(4)), zero)
        props = []
        for i in range(N):
            kb = [l[a] - sv[a] + Ps[i][a] for a in range(4)]
            props.append(ma(slash(kb), ms(kap, g5)))
        numer = R(0)
        for Q0, QL, sgn in zip(Q0s, Qlegs, sign_list):
            Mt = mm(mm(gam[mu], Q0), props[0])
            for jj in range(r):
                Mt = mm(Mt, mm(gam[nus[perm[jj]]], QL))
                Mt = mm(Mt, props[jj + 1])
            numer += sgn * tr(Mt)
        total += reduce_loop(numer, N, Delta)
    total = simplex_int(total, N)
    return total * ((-1) ** (r + 1))

def kernel_diff_leg(mu, nus, moms):
    # BMHV minus vector-like loop with P_chi on the FIRST leg in each ordering (wrong slot; control)
    r = len(nus); N = r + 1; total = R(0)
    for perm in itertools.permutations(range(r)):
        Ps = []
        for jj in range(r):
            P = [zero] * 4
            for ll in range(jj, r):
                P = [P[a] + moms[perm[ll]][a] for a in range(4)]
            Ps.append(P)
        Ps.append([zero] * 4)
        xN = one - sum(xs[:N - 1], zero); X = list(xs[:N - 1]) + [xN]
        sv = [sum((X[i] * Ps[i][a] for i in range(N)), zero) for a in range(4)]
        P2 = [sum((Ps[i][a] ** 2 for a in range(4)), zero) for i in range(N)]
        Delta = sum((X[i] * P2[i] for i in range(N)), zero) - sum((sv[a] ** 2 for a in range(4)), zero)
        props = [ma(slash([l[a] - sv[a] + Ps[i][a] for a in range(4)]), ms(kap, g5)) for i in range(N)]
        numer = R(0)
        for Q0, Q1, Qr, sgn in [(Qch, Qch, Qch, one), (ms(yR, Id), ms(yR, PR), ms(yR, Id), -one), (ms(yL, Id), ms(yL, PL), ms(yL, Id), -one)]:
            Mt = mm(mm(gam[mu], Q0), props[0])
            for jj in range(r):
                QL = Q1 if jj == 0 else Qr
                Mt = mm(Mt, mm(gam[nus[perm[jj]]], QL)); Mt = mm(Mt, props[jj + 1])
            numer += sgn * tr(Mt)
        total += reduce_loop(numer, N, Delta)
    return simplex_int(total, N) * ((-1) ** (r + 1))

# difference: BMHV (Q everywhere) minus sum_chi (y_chi P_chi at current vertex, y_chi on legs)
Q0s = [Qch, ms(yR, PR), ms(yL, PL)]
Qlegs = [Qch, ms(yR, Id), ms(yL, Id)]
sgns = [one, -one, -one]

S = {n: Symbol(n) for n in names}
def tosym(poly):
    out = 0
    for exps, c in poly.terms():
        t = Rational(c.x.numerator, c.x.denominator) + I * Rational(c.y.numerator, c.y.denominator)
        for nm, e in zip(names, exps):
            t *= S[nm] ** e
        out += t
    return expand(out)

ok = True
def check(name, cond):
    global ok
    print(('[PASS] ' if cond else '[FAIL] ') + name); ok &= bool(cond)

# ---------------- two-point ----------------
print('== two-point, direct DR'); sys.stdout.flush()
ps = [S[f'p{i}'] for i in range(4)]; qs = [S[f'q{i}'] for i in range(4)]
p2 = sum(v ** 2 for v in ps)
dY = S['yR'] - S['yL']
allok = True
for mu in range(4):
    for nu in range(4):
        K = tosym(kernel_diff(mu, [nu], [p], Q0s, Qlegs, sgns))
        exp_ = Rational(1, 3) * dY ** 2 * p2 * (1 if mu == nu else 0)
        if simplify(K - exp_) != 0:
            allok = False; print('  mismatch', mu, nu, factor(K))
check('2-pt: K*_{mu nu} = (1/3)(yR-yL)^2 p^2 delta_{mu nu} exactly (no p_mu p_nu, no odd, DR j_F)', allok)
print('   (%.0fs)' % (time.time() - t0)); sys.stdout.flush()

# ---------------- three-point ----------------
print('== three-point, direct DR')
dY3 = S['yR'] ** 3 - S['yL'] ** 3
a_exp = -Rational(4, 3) * dY3
allok = True; evenok = True
for mu in range(4):
    for nu in range(4):
        for rho in range(4):
            K = tosym(kernel_diff(mu, [nu, rho], [p, q], Q0s, Qlegs, sgns))
            exp_ = sum(a_exp * LeviCivita(mu, nu, rho, s) * (ps[s] - qs[s]) for s in range(4))
            d = simplify(K - exp_)
            if d != 0:
                allok = False; print('  mismatch', mu, nu, rho, factor(K))
    print('   mu=%d done (%.0fs)' % (mu, time.time() - t0)); sys.stdout.flush()
check('3-pt: K*_{mu nu rho} = -(4/3)(yR^3-yL^3) eps_{mu nu rho s}(p-q)_s exactly (no even part, no mixed charges)', allok)

# ---------------- four-point at zero momentum ----------------
print('== four-point, zero external momentum (only UV poles of hat terms; Delta-independent)')
# use a dummy nonzero momentum routing to give Delta; degree-0 terms are Delta^0 so any routing works
z = [zero] * 4
res = {}
for idx in [(0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0), (0, 1, 2, 3), (0, 0, 0, 1), (2, 3, 2, 3)]:
    mu, *nus = idx
    # zero momenta: Delta = 0, numerator has no ext momenta; only m = N-2 = 2 terms contribute (Delta^0)
    K = tosym(kernel_diff(mu, nus, [z, z, z], Q0s, Qlegs, sgns))
    res[idx] = factor(K); print('  K4', idx, res[idx])
c = Rational(2, 3) * dY ** 4
check('4-pt: K* = (2/3)(yR-yL)^4 (dd+dd+dd)', simplify(res[(0, 0, 0, 0)] - 3 * c) == 0 and all(simplify(res[k] - c) == 0 for k in [(0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0), (2, 3, 2, 3)]) and res[(0, 1, 2, 3)] == 0 and res[(0, 0, 0, 1)] == 0)
# ---------------- controls ----------------
print('== controls')
# (i) failing control: put P_chi on leg nu instead of the current vertex -> must NOT give the BZ form
Q0c = [Qch, ms(yR, Id), ms(yL, Id)]
mu, nu, rho = 0, 1, 2
Kc = tosym(kernel_diff_leg(mu, [nu, rho], [p, q]))
Kt = tosym(kernel_diff(mu, [nu, rho], [p, q], Q0s, Qlegs, sgns))
print('  control (P_chi on leg 1, ordered):', factor(Kc))
print('  true   :', factor(Kt))
check('control: gamma5 slot matters (kernel changes)', simplify(Kc - Kt) != 0)
# (ii) consistent anomaly: (p+q)_mu K*_{mu nu rho} must be -(1/2)*... compare with covariant/consistent ratio
print('ALL PASS' if ok else 'SOME FAIL', '(%.0fs)' % (time.time() - t0))
