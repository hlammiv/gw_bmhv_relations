"""Checks of Buras-Weisz NPB333 (1990) 66 one-loop structures, eqs. (4.5)-(4.17), (4.21),
against Track K's HV parameter tau.  Explicit Euclidean gamma matrices in D = 4..12
(n = D-4 = -2 eps), gamma5 = g0 g1 g2 g3.  Runs in a few seconds, < 200 MB.
Nothing is read from papers/; all inputs are typed from the printed equations."""
import itertools, numpy as np, sympy as sp

def gammas(D):
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)]
    k = D // 2; g = []
    for i in range(k):
        for a in (0, 1):
            m = np.eye(1, dtype=complex)
            for j in range(k):
                m = np.kron(m, s[2] if j < i else (s[a] if j == i else np.eye(2)))
            g.append(m)
    return g

def setup(D):
    g = gammas(D); one = np.eye(g[0].shape[0], dtype=complex)
    g5 = g[0] @ g[1] @ g[2] @ g[3]
    assert np.allclose(g5 @ g5, one)
    return g, one, g5

def structures(D, hv=True):
    """lists of (A,B) pairs: tensor = sum A (x) B.  hv: Gamma = bar-gamma_nu (1-g5); else g5-free NDR."""
    g, one, g5 = setup(D)
    if hv:
        Gm = [g[v] @ (one - g5) for v in range(4)]          # Gamma  = bar gamma (1-g5)
        Gp = [g[v] @ (one + g5) for v in range(D)]          # Gamma+ = gamma (1+g5), D-dim as printed
    else:
        Gm = [g[v] for v in range(D)]; Gp = [g[v] for v in range(D)]
    R = range(D)
    S = {}
    S['tree'] = [(G, G) for G in Gm]
    S['Xa'] = [(g[m] @ g[r] @ G @ g[r] @ g[m], G) for m in R for r in R for G in Gm] + \
              [(G, g[m] @ g[r] @ G @ g[r] @ g[m]) for m in R for r in R for G in Gm]
    S['Xb'] = [(g[m] @ g[r] @ G, g[m] @ g[r] @ G) for m in R for r in R for G in Gm] + \
              [(G @ g[r] @ g[m], G @ g[r] @ g[m]) for m in R for r in R for G in Gm]
    S['Xc'] = [(g[m] @ g[r] @ G, G @ g[r] @ g[m]) for m in R for r in R for G in Gm] + \
              [(G @ g[r] @ g[m], g[m] @ g[r] @ G) for m in R for r in R for G in Gm]
    if hv:
        H = range(4, D); B4 = range(4)
        S['flip'] = [(Gm[v], g[v] @ (one + g5)) for v in B4] + [(g[v] @ (one + g5), Gm[v]) for v in B4]
        # last bracket of (4.17) as printed
        S['H417'] = [(g[t] @ g[r] @ g[m] @ g5, g[t] @ g[r] @ g[m] @ g5) for t in B4 for r in B4 for m in H] + \
                    [(2 * g[m], g[m]) for m in H] + [(-2 * g[m] @ g5, g[m] @ g5) for m in H]
        # Track K's two-hat structures, same order (b) and reversed (c)
        S['HHb'] = [(g[a] @ g[b] @ G, g[a] @ g[b] @ G) for a in H for b in H for G in Gm]
        S['HHc'] = [(g[a] @ g[b] @ G, G @ g[b] @ g[a]) for a in H for b in H for G in Gm]
        # single-hat part of the same-order structure
        S['H1b'] = [(g[a] @ g[r] @ G, g[a] @ g[r] @ G) for a in H for r in B4 for G in Gm] + \
                   [(g[r] @ g[a] @ G, g[r] @ g[a] @ G) for a in H for r in B4 for G in Gm]
    return S, Gp, g, one, g5

def proj_single(pairs, Gp):          # (4.21): E_{ab,cd} (G+)_{bc} (G+)_{da} = sum_s Tr[A G+_s B G+_s]
    tot = 0
    for A, B in pairs:
        M = sum(G @ B @ G for G in Gp)
        tot += np.trace(A @ M)
    return tot

def proj_double(pairs, Gp):          # alternative: Tr[A G+_s] Tr[B G+_s]
    return sum(sum(np.trace(A @ G) * np.trace(B @ G) for G in Gp) for A, B in pairs)

def fit(vals, ns, deg=3):
    n = sp.symbols('n'); pts = [(sp.Integer(a), sp.nsimplify(round(v.real, 8))) for a, v in zip(ns, vals)]
    p = sp.interpolate(pts[:deg + 1], n)
    for a, v in pts[deg + 1:]:
        assert sp.simplify(p.subs(n, a) - v) == 0, "held-out point fails"
    return sp.expand(p)

n, eps, N, nF = sp.symbols('n epsilon N n_F')
print("== A. projections (4.21), ratio to tree, as polynomials in n and in eps (n=-2eps) ==")
Ds = [4, 6, 8, 10, 12]; ns = [D - 4 for D in Ds]
res = {}
for hv in (True, False):
    acc = {}
    for D in Ds:
        S, Gp, *_ = structures(D, hv)
        t = proj_single(S['tree'], Gp)
        for k, v in S.items():
            acc.setdefault(k, []).append(proj_single(v, Gp) / t)
        if hv:
            td = proj_double(S['tree'], Gp)
            for k in ('HHb', 'HHc', 'Xb', 'Xc'):
                acc.setdefault(k + '_dbl', []).append(proj_double(S[k], Gp) / td)
    for k, v in acc.items():
        assert max(abs(np.imag(v))) < 1e-8
        p = fit(v, ns)
        res[(hv, k)] = p
        print(("HV " if hv else "NDR"), f"{k:8s}", " n:", p, "   eps:", sp.expand(p.subs(n, -2 * eps)))
h = lambda k: sp.expand(res[(True, k)].subs(n, -2 * eps)); d = lambda k: sp.expand(res[(False, k)].subs(n, -2 * eps))
# sums contain two terms (a/b, primed) so A_i = X/2 with signs of (4.5)
chk = {
 "A1 HV  = 4(1+eps^2)":      sp.expand(h('Xa') / 2 - 4 * (1 + eps**2)),
 "A3 HV  = 4(1+eps^2)":      sp.expand(h('Xc') / 2 - 4 * (1 + eps**2)),
 "A2 HV  = -4(4-eps-eps^2)": sp.expand(-h('Xb') / 2 + 4 * (4 - eps - eps**2)),
 "A1 NDR = 4(1-eps)^2":      sp.expand(d('Xa') / 2 - 4 * (1 - eps)**2),
 "A3 NDR = 4(1-eps)^2":      sp.expand(d('Xc') / 2 - 4 * (1 - eps)**2),
 "A2 NDR = -4(4-eps-eps^2)": sp.expand(-d('Xb') / 2 + 4 * (4 - eps - eps**2)),
 "flip projects to 0":       h('flip'),
 "single-hat part of b projects to 0": h('H1b'),
 "(4.17) last bracket projects to 0": h('H417'),
}
for k, v in chk.items():
    print(f"  [{'ok' if v == 0 else 'FAIL: ' + str(v)}] {k}")
print("  two-hat structures: same order ->", res[(True, 'HHb')], "; reversed ->", res[(True, 'HHc')],
      "  => tau(single-trace projection) =", sp.diff(res[(True, 'HHb')], n).subs(n, 0))
print("  double-trace projection: same order ->", res[(True, 'HHb_dbl')], "; reversed ->", res[(True, 'HHc_dbl')],
      "  => tau =", sp.diff(res[(True, 'HHb_dbl')], n).subs(n, 0))
print("  Track K a_b = -2 tau, a_c = -2(2-tau) at tau=2: -4, 0;  BW HV: d/deps Xb/2 =",
      sp.diff(h('Xb') / 2, eps).subs(eps, 0), ", d/deps Xc/2 =", sp.diff(h('Xc') / 2, eps).subs(eps, 0))

print("\n== B. exact tensor form of (4.10)+(4.17), D = 6, 8 ==")
def tens(pairs):
    return sum(np.kron(A, B) for A, B in pairs)
for D in (6, 8):
    S, Gp, g, one, g5 = structures(D, True); e = -(D - 4) / 2
    T = {k: tens(v) for k, v in S.items()}
    c1 = T['Xa'] / 2 - (4 * (1 + e**2) * T['tree'] - 4 * e * T['flip'])
    ER = T['Xa'] - T['Xc']                       # R Gamma (x) Gamma R of (4.16)
    c3 = T['Xc'] / 2 - (4 * (1 + e**2) * T['tree'] - 4 * e * T['flip'] - ER / 2)
    c2 = -T['Xb'] / 2 - (-4 * (4 - e - e**2) * T['tree'] - 4 * e * T['flip'] - ER / 2 - 4 * T['H417'])
    sumrule = T['Xb'] + T['Xc'] - 2 * (6 * D - 4) * T['tree']
    print(f"  D={D}: |C1 residual|={abs(c1).max():.2e}  |C3 residual|={abs(c3).max():.2e}  "
          f"|C2 residual as printed|={abs(c2).max():.2e}   |Xb+Xc-2(6D-4)tree| (HV)={abs(sumrule).max():.2e}")
    # what the C2 residual is made of, by projection
    pr = lambda M: None
print("  (C1 and C3 are identities by construction; the C2 line tests the printed last bracket of (4.17).)")

print("\n== C. colour and anomalous-dimension bookkeeping (sympy) ==")
b0 = sp.Rational(11, 3) * N - sp.Rational(2, 3) * nF
CF = (N**2 - 1) / (2 * N)
for s in (1, -1):
    pre = (N - s) / (2 * N)
    gN = pre * (-21 + s * 57 / N - s * sp.Rational(19, 3) * N + s * sp.Rational(4, 3) * nF)      # (5.2)
    gH = pre * (-21 + s * 57 / N + s * 23 * N - s * 4 * nF)                                    # (5.3)
    BN, BH = s * 11 * pre, s * 7 * pre                                                          # (5.5),(5.6)
    U = pre * (-21 + s * 57 / N + s * sp.Rational(223, 3) * N - s * sp.Rational(40, 3) * nF)   # (5.10)
    print(f"  sign {s:+d}: U_NDR-U(5.10) =", sp.simplify(2 * b0 * BN + gN - U), "; U_HV-U(5.10) =", sp.simplify(2 * b0 * BH + gH - U),
          "; dgamma~ =", sp.factor(gH - gN), "; -2 b0 dB =", sp.factor(-2 * b0 * (BH - BN)))
    # Track K: r^HV(tau)-r^NDR(BMU) in the +- basis from tex matrices, cross-line part
    tau = sp.symbols('tau')
    # full VLL Delta r(tau): rows (O, Ot)
    dr = sp.Matrix([[(2 * N**2 - 2 - tau) / N, tau], [(tau + 2) / 2, (N**2 - 2) * (tau + 2) / (2 * N)]])
    # O_pm = (O +- Ot)/2 ; <O_s> = sum r_{s s'} O_s'
    P = sp.Matrix([[1, 1], [1, -1]]) / 2; drpm = sp.simplify(P * dr * P.inv())
    i = 0 if s == 1 else 1
    print("          Track K Delta r_pm(tau) diag - 4CF =", sp.factor(sp.simplify(drpm[i, i] - 4 * CF)),
          " off-diag =", sp.factor(drpm[i, 1 - i]),
          "; at tau=2:", sp.factor(sp.simplify((drpm[i, i] - 4 * CF).subs(tau, 2))), " vs -(B_HV-B_NDR) =", sp.factor(-(BH - BN)),
          "; 2 b0 (Delta r - 4CF)|tau=2 - dgamma~ =", sp.simplify(2 * b0 * (drpm[i, i] - 4 * CF).subs(tau, 2) - (gH - gN)))
print("  gamma_J^(1) HV (5.1) = (N^2-1)/N * 2 b0 ; 2 b0 * (2 C_F) =", sp.simplify(2 * b0 * 2 * CF), " ratio:",
      sp.simplify(((N**2 - 1) / N * 2 * b0) / (2 * b0 * 2 * CF)))
# +- mixing of the finite parts from BW Table 1 colour factors V(tau,sigma)(N-sigma)/(8N^2)
tau = sp.symbols('tau'); f1, f2, f3 = sp.symbols('f1 f2 f3')
def V(i, t, s): return {1: 2 * N * (N + s + t), 2: 2 * N * (s + t), 3: 2 * N * s * t * (N + s + t)}[i]
for t in (1, -1):
    s = -t
    mix = sp.simplify(sum(V(i, t, s) * f for i, f in ((1, f1), (2, f2), (3, f3))) * (N - s) / (8 * N**2))
    hvmix = mix.subs({f1: 0, f3: sp.Rational(1, 2) * (-2 * (2 - tau))})   # f = (1/2) dA/deps: HV A1'=0, A3' = a_c
    print(f"  finite O_{'+' if t==1 else '-'} -> O_{'+' if s==1 else '-'}: ", sp.factor(mix), ";  HV(tau):", sp.factor(hvmix),
          "; tau=0:", sp.factor(hvmix.subs(tau, 0)), " tau=2:", hvmix.subs(tau, 2))
