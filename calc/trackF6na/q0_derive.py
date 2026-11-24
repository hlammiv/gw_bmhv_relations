"""q0: symbolic derivation (sympy) of the N-insertion transverse supertraces of ONE transverse direction, N = 3, 4,
with any even set S of DD insertions, and their small-T (scaling-region) limits.  Writes the lambdified-ready
expressions to tf6_factors.pkl (srepr strings) for tf6_common.py.

Chain (one closed fermion loop with N vertices):  Str[(-1)^F  E1 X1 h1  E2 X2 h2 ... EN XN hN],
  E_i = exp(i kappa_i (a + a^dag)), kappa_i = khat_i/sqrt(2w);  h_i = exp(-t_i H), H = 2w(N_B + N_F), u_i = e^{-2w t_i};
  X_i = DD = sqrt(2w)(psi^dag a + psi a^dag) for i in S, X_i = 1 otherwise.
Bosons (derived from BCH, moving u^N to the right; valid for any N):
  Tr[e^{X1} u1^N ... e^{XN} uN^N] = exp[ (sum A)(sum B)(1/2 + Q/(1-Q)) + 1/2 sum_{i<j}(B_i A_j - A_i B_j) ] / (1-Q),
  X_i = alpha_i a^dag + beta_i a,  A_i = alpha_i P_i, B_i = beta_i / P_i,  P_i = u_1...u_{i-1},  Q = u_1...u_N.
  Insertions right of e^{X_p}:  e^X a = (d_beta - alpha/2) e^X,  e^X a^dag = (d_alpha + beta/2) e^X.
Fermion (one direction, |0>,|1>): <0|DD|1> = r a^dag, <1|DD|0> = r a (r = sqrt(2w)); (-1)^F = diag(1,-1);
  h = u^{N_B} diag(1,u).  Start in F0 in {0,1}; the DD's in S alternate; the fermion is |1> during h_i for the i's
  after an odd (F0=0) / even (F0=1) number of DD's; sign (-1)^F0.
Normalization: P_S = (value)/m0 with m0 = value(S = empty)  (so P_S is the ratio, as in calc/trackF5).
"""
import sympy as sy
import pickle, os, sys, itertools

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

r2 = sy.Symbol('r2', positive=True)       # 2w
out = {}
for N in (3, 4):
    u = sy.symbols(f'u1:{N+1}', positive=True)
    k = sy.symbols(f'k1:{N+1}', real=True)      # kappa_i
    al = sy.symbols(f'a1:{N+1}'); be = sy.symbols(f'b1:{N+1}')
    Q = sy.prod(u)
    P = [sy.prod(u[:i]) for i in range(N)]
    A = [al[i] * P[i] for i in range(N)]; B = [be[i] / P[i] for i in range(N)]
    expo = sum(A) * sum(B) * (sy.Rational(1, 2) + Q / (1 - Q)) + sy.Rational(1, 2) * sum(
        B[i] * A[j] - A[i] * B[j] for i in range(N) for j in range(i + 1, N))
    Z = sy.exp(expo) / (1 - Q)
    sub = {al[i]: sy.I * k[i] for i in range(N)}; sub.update({be[i]: sy.I * k[i] for i in range(N)})
    m0 = sy.simplify((Z * (1 - Q)).subs(sub))
    e0 = sy.expand(expo.subs(sub))

    def ins(kind, p, F):
        return sy.diff(F, be[p]) - al[p] / 2 * F if kind == 'a' else sy.diff(F, al[p]) + be[p] / 2 * F

    res = {'e0': e0}
    for size in (2, 4):
        for S in itertools.combinations(range(N), size):
            total = 0
            for F0 in (0, 1):
                F = Z
                state = F0
                kinds = {}
                for p in S:
                    kinds[p] = 'ad' if state == 0 else 'a'      # <0|DD|1> = r a^dag ; <1|DD|0> = r a
                    state = 1 - state
                for p in sorted(S, reverse=True):
                    F = ins(kinds[p], p, F)
                # fermion weights: state during h_i
                state = F0; wgt = 1
                for i in range(N):
                    if i in S:
                        state = 1 - state
                    if state == 1:
                        wgt *= u[i]
                total += (-1)**F0 * wgt * F
            val = r2**(size // 2) * total
            ratio = sy.simplify(sy.powsimp(sy.expand(val.subs(sub) / (Z.subs(sub))), combine='exp') * 1)
            # (Z.subs(sub)) = m0/(1-Q); the fermion trace of the empty chain is (1-Q): ratio to m0 = ratio/(1-Q)
            ratio = sy.simplify(ratio / (1 - Q))
            res[tuple(i + 1 for i in S)] = ratio
            z = sy.simplify(ratio.subs({kk: 0 for kk in k}))
            check(f'N={N} S={tuple(i+1 for i in S)}: vanishes at khat = 0 (level pairing)', z == 0, '' if z == 0 else str(z))
    out[N] = {key: sy.srepr(v) for key, v in res.items()}

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tf6_factors.pkl'), 'wb') as f:
    pickle.dump(out, f)
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)
