"""Track D, part 2: one-loop QCD corrections to (V-A)x(V-A) four-quark operators, BMHV vs GW-hatted
vs NDR, and the evanescent conventions.

Kinematics / regulator (stated assumption): all external momenta zero, IR regulated by a common
mass m in every propagator DENOMINATOR (numerators massless), Feynman gauge.  Then every one-loop
diagram is   s * a_s * colour * I(d) * [gamma_al gamma_rho ... (x) ... ]  with the single integral
    I(d) = (16 pi^2/d) int d^dk/(2pi)^d k^2/(k^2+m^2)^3 = (1/4)(1/eps + const),
so a Dirac structure with coefficient c = c0 + c1*eps relative to the tree operator contributes
    a_s * colour * s * [ c0/4 (1/eps + const) + c1/4 ].
c0 is fixed by 4D algebra; c1 is what depends on the gamma5 / evanescent prescription, and
differences of c1 between prescriptions are regulator independent (UV pole times O(eps) algebra).
Signs: s_a = +1 (gluon along one Dirac line), s_b = -1 (out-out or in-in), s_c = +1 (out-in across lines).
The (1-xi) part of the gluon propagator gives kslash kslash = k^2 next to each vertex and hence
exactly the tree structure for every definition, so differences are gauge independent.

Diagram classes for  [1 Gamma 2] (x) [3 Gamma 4]:
  a : g_al g_rho Gamma g_rho g_al (x) Gamma          (and the same on the other line)
  b : g_al g_rho Gamma (x) g_al g_rho Gamma          (out-out),   b': Gamma g_rho g_al (x) Gamma g_rho g_al (in-in)
  c : g_al g_rho Gamma (x) Gamma g_rho g_al          (out-in)

Operator definitions (P_- = P_L, P_+ = P_R):
  HV    : Gamma = gbar_mu P_-                                   (standard BMHV operator)
  GW(lam): product of covariant-hat Noether currents psibar gamma_mu Phat_-[A] psi; by the exact
           identity Phat_-[A] S_A = S_A P_+ its Green functions are those of Gamma = gamma_mu with P_-
           on the incoming external legs; index contraction  gbar.gbar + lam * ghat.ghat  (lam=1: d-dim)
  EXT   : same with P_+ also on the outgoing legs (check-hat on psibar)  -> must equal GW
  LUS   : psibar P_+ gamma_mu Phat_- psi  (Luscher's asymmetric L-current): Gamma = P_+ gamma_mu, P_- external
  NDR   : anticommuting g5 (on open lines: g5 moved to the external leg), "Greek" projection (label NDR(BW) in the code = this projection).

Physical projection in BMHV.  After the loop, structures  ghat^a ghat^b gbar P (x) ghat_a ghat_b gbar P appear.
Family of conventions:  E_tau = sum_ab ghat^a ghat^b gbar P (x) ghat_a ghat_b gbar P - tau*n*(gbar P (x) gbar P),
  tau = 1: antisymmetrized (Dugan-Grinstein-like; equals partial trace over the extra-dimensional factor),
  tau = 0: unsymmetrized ordered structures are evanescent (Naterop-Stoffer B-conserving convention).
The script computes x (tau=1 coefficient, by partial trace) and y (coefficient of the antisymmetric
two-hat structure), so that  c(tau) = x - (1-tau)*n*y.
"""
import itertools
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import numpy as np
import sympy as sp
from bmhv import Alg, interp, rat, nsym, eps

tau, lam, Nc = sp.symbols('tau lambda N')
NS_X = (0, 2, 4, 6, 8)
NS_Y = (2, 4, 6)


def ptr(alg, X):
    N = alg.dim // 4
    return np.trace(X.reshape(4, N, 4, N), axis1=1, axis2=3) / N


def basis4():
    A = Alg(0)
    g = A.g; P = {'L': A.Pm, 'R': A.Pp}
    B = {}
    for a in 'LR':
        for b in 'LR':
            B['V' + a + b] = sum(np.kron(g[m] @ P[a], g[m] @ P[b]) for m in range(4))
            B['S' + a + b] = np.kron(P[a], P[b])
        B['T' + a + a] = sum(np.kron(g[m] @ g[r] @ P[a], g[m] @ g[r] @ P[a]) for m in range(4) for r in range(4) if m != r)
    return B


B4 = basis4()
NAMES = list(B4)
BMAT = np.array([B4[k].reshape(-1) for k in NAMES]).T


def decompose(M16):
    sol, res, *_ = np.linalg.lstsq(BMAT, M16.reshape(-1), rcond=None)
    assert np.abs(BMAT @ sol - M16.reshape(-1)).max() < 1e-8, "structure outside the 4D basis"
    return {k: v for k, v in zip(NAMES, sol)}


def lines(alg, defn, cls):
    """yield (weight, X1, X2) for all index assignments of diagram class cls."""
    g = alg.g; one = alg.one
    if defn == 'HV':
        mus = [(1, m) for m in alg.idx['b']]; vtx = lambda m: g[m] @ alg.Pm; EL, ER = one, one
    elif defn in ('GWbar', 'GWhat'):
        mus = [(1, m) for m in alg.idx['b' if defn == 'GWbar' else 'h']]; vtx = lambda m: g[m]; EL, ER = one, alg.Pm
    elif defn in ('EXTbar', 'EXThat'):
        mus = [(1, m) for m in alg.idx['b' if defn == 'EXTbar' else 'h']]; vtx = lambda m: g[m]; EL, ER = alg.Pp, alg.Pm
    elif defn in ('LUSbar', 'LUShat'):
        mus = [(1, m) for m in alg.idx['b' if defn == 'LUSbar' else 'h']]; vtx = lambda m: alg.Pp @ g[m]; EL, ER = one, alg.Pm
    else:
        raise ValueError(defn)
    R = range(alg.D)
    for w, m in mus:
        V = vtx(m)
        if cls == 'tree':
            yield w, EL @ V @ ER, EL @ V @ ER
            continue
        for al, rho in itertools.product(R, R):
            ga, gr = g[al], g[rho]
            if cls == 'a':
                if al == 0 and rho == 0:
                    Xa = sum(g[a_] @ g[r_] @ V @ g[r_] @ g[a_] for a_ in R for r_ in R)
                    yield w, EL @ Xa @ ER, EL @ V @ ER
            elif cls == 'b':
                yield w, EL @ ga @ gr @ V @ ER, EL @ ga @ gr @ V @ ER
            elif cls == "b'":
                yield w, EL @ V @ gr @ ga @ ER, EL @ V @ gr @ ga @ ER
            elif cls == 'c':
                yield w, EL @ ga @ gr @ V @ ER, EL @ V @ gr @ ga @ ER


def x_coeffs(defn, cls):
    """tau=1 (partial-trace) coefficients on the 4D basis, as polynomials in n."""
    vals = {}
    for n in NS_X:
        alg = Alg(n)
        if defn.endswith('hat') and n == 0:
            for k in NAMES:
                vals.setdefault(k, {})[n] = sp.Integer(0)
            continue
        M = np.zeros((16, 16), complex)
        for w, X1, X2 in lines(alg, defn, cls):
            M += w * np.kron(ptr(alg, X1), ptr(alg, X2))
        for k, v in decompose(M).items():
            vals.setdefault(k, {})[n] = rat(v)
    return {k: interp(v) for k, v in vals.items() if any(x != 0 for x in v.values())}


def y_coeff(defn, cls):
    """(degree-1 ansatz in n: fitted through n = 2, 4 and checked at n = 6)
    coefficient of A2 = sum_{a != b, nu} (ghat^a ghat^b gbar^nu P_-) (x) (ghat_a ghat_b gbar_nu P_-)."""
    vals = {}
    for n in NS_Y:
        alg = Alg(n)
        Bs = np.array([(alg.g[a] @ alg.g[b] @ alg.g[nu] @ alg.Pm).reshape(-1)
                       for a in alg.idx['h'] for b in alg.idx['h'] if a != b for nu in range(4)])
        gram = Bs.conj() @ Bs.T                 # <B_i, B_j>; A2 = sum_i B_i (x) B_i, so <A2,A2> = sum_ij gram_ij^2
        norm = np.sum(gram * gram)
        num = 0
        for w, X1, X2 in lines(alg, defn, cls):
            t1 = Bs.conj() @ X1.reshape(-1); t2 = Bs.conj() @ X2.reshape(-1)
            num += w * np.sum(t1 * t2)
        vals[n] = rat(num / norm)
    return interp(vals)


def greek():
    """NDR Greek projection: c = [G1 g_t G2 g_t] / [g_mu g_t g_mu g_t] in d dimensions (no gamma5 needed on
    open lines).  Returns (c_b, c_c) as series in eps."""
    num_b, num_c, den = {}, {}, {}
    for n in (0, 2, 4, 6, 8, 10):
        alg = Alg(n); g = alg.g; R = range(alg.D)
        den[n] = rat(sum(np.sum((g[m] @ g[t]) * (g[m] @ g[t]).T) for m in R for t in R) / alg.dim)
        nb = nc = 0
        for al, rho in itertools.product(R, R):
            W = g[al] @ g[rho]
            for m in R:
                X = W @ g[m]; Xr = X.conj().T          # reversed string (hermitian gammas)
                for t in R:
                    Y = X @ g[t]
                    nb += np.sum(Y * Y.T)              # tr[X g_t X g_t]
                    nc += np.sum(Y * (Xr @ g[t]).T)    # tr[X g_t X_reversed g_t]
        num_b[n] = rat(nb / alg.dim); num_c[n] = rat(nc / alg.dim)
    out = []
    for num in (num_b, num_c):
        r = sp.cancel(interp(num) / interp(den))
        out.append(sp.series(r.subs(nsym, -2 * eps), eps, 0, 2).removeO())
    return out


def c_of(defn, cls):
    x = x_coeffs(defn, cls)
    y = y_coeff(defn, cls) if cls in ('b', "b'", 'c') else sp.Integer(0)
    res = {}
    for k, v in x.items():
        res[k] = sp.expand(v - ((1 - tau) * nsym * y if k == 'VLL' else 0))
    return res, y


if __name__ == '__main__':
    print("NDR Greek projection (d = 4 - 2 eps):")
    gb, gc = greek()
    print(f"  g g g (x) g g g (same order)   -> {gb}   [Aebischer-Pesut 2208.10513 Greek identities, a_i=1: 4(4 - eps)]")
    print(f"  g g g (x) g g g (reversed)     -> {gc}   [Herrlich-Nierste hep-ph/9412375: 4 - 8 eps]")
    assert sp.expand(gb - (16 - 4 * eps)) == 0 and sp.expand(gc - (4 - 8 * eps)) == 0
    ndr = {'a': 4 - 8 * eps, 'b': gb, "b'": gb, 'c': gc}

    table = {}
    for defn in ('HV', 'GWbar', 'GWhat', 'EXTbar', 'EXThat', 'LUSbar', 'LUShat'):
        tr = x_coeffs(defn, 'tree')
        print(f"\n{defn}: tree = {tr}")
        for cls in ('a', 'b', "b'", 'c'):
            c, y = c_of(defn, cls)
            table[(defn, cls)] = c
            print(f"   class {cls:2s}: " + ", ".join(f"{k}: {sp.factor(v) if v.is_polynomial(nsym) and tau not in v.free_symbols else v}" for k, v in c.items()) + f"    (y = {y})")
    # EXT == GW
    for part in ('bar', 'hat'):
        for cls in ('a', 'b', "b'", 'c'):
            assert all(sp.expand(table[('GW' + part, cls)].get(k, 0) - table[('EXT' + part, cls)].get(k, 0)) == 0 for k in NAMES)
    print("\n[ok] EXT (projectors on both external legs) == GW (P_- on incoming legs only)")

    def csum(prefix, cls):
        return sp.expand(table[(prefix + 'bar', cls)].get('VLL', 0) + lam * table[(prefix + 'hat', cls)].get('VLL', 0))

    def c1(expr):   # O(eps) coefficient with n = -2 eps
        return sp.expand(sp.expand(expr.subs(nsym, -2 * eps)).coeff(eps, 1))

    def c0(expr):
        return sp.expand(expr.subs(nsym, 0))

    schemes = {
        'NDR(BW)': {k: sp.expand(v).coeff(eps, 1) for k, v in ndr.items()},
        'HV': {k: c1(table[('HV', k)]['VLL']) for k in ('a', 'b', "b'", 'c')},
        'GW': {k: c1(csum('GW', k)) for k in ('a', 'b', "b'", 'c')},
        'LUS': {k: c1(csum('LUS', k)) for k in ('a', 'b', "b'", 'c')},
    }
    for k in ('a', 'b', "b'", 'c'):
        assert c0(table[('HV', k)]['VLL']) == {'a': 4, 'b': 16, "b'": 16, 'c': 4}[k]
        assert c0(csum('GW', k)) == {'a': 4, 'b': 16, "b'": 16, 'c': 4}[k]
    print("\nO(eps) coefficients c1 of the LL structure (c = c0 + c1 eps, c0 = 4,16,16,4):")
    for s, v in schemes.items():
        print(f"  {s:8s}: " + ",  ".join(f"c1_{k} = {sp.factor(val)}" for k, val in v.items()))
    print("  HV class a also generates  gbar P_+ (x) gbar P_- :", table[('HV', 'a')].get('VRL'), " (n = -2 eps)")

    # finite one-loop matrix elements, Q2 = colour-singlet currents, Q1 = colour-crossed
    CF = (Nc**2 - 1) / (2 * Nc)
    Q1, Q2 = sp.symbols('Q1 Q2')

    def r_matrix(c):
        mix2 = sp.Rational(1, 2) * (Q1 - Q2 / Nc); mix1 = sp.Rational(1, 2) * (Q2 - Q1 / Nc)
        rQ2 = (2 * CF * c['a'] * Q2 + (-c['b'] - c["b'"] + 2 * c['c']) * mix2) / 4
        rQ1 = ((2 * c['a'] - c['b'] - c["b'"]) * mix1 + 2 * CF * c['c'] * Q1) / 4
        return sp.expand(rQ1), sp.expand(rQ2)

    # leading-order ADM check from c0: bare 1/eps coefficients
    p1, p2 = r_matrix({'a': 4, 'b': 16, "b'": 16, 'c': 4})
    # wave-function renormalization (Feynman gauge, Z_2 = 1 - C_F a_s/eps, four legs): -2 C_F per operator
    p1 = sp.expand(p1 - 2 * CF * Q1); p2 = sp.expand(p2 - 2 * CF * Q2)
    g0 = sp.Matrix([[-2 * p1.coeff(Q1), -2 * p1.coeff(Q2)], [-2 * p2.coeff(Q1), -2 * p2.coeff(Q2)]])
    print("\nLO anomalous-dimension matrix from the pole parts:", sp.simplify(g0))
    assert sp.simplify(g0 - sp.Matrix([[-6 / Nc, 6], [6, -6 / Nc]])) == sp.zeros(2, 2)

    print("\nFinite one-loop differences  <Q_i>^scheme - <Q_i>^NDR(BW)  in units of a_s (LL sector):")
    for s in ('HV', 'GW', 'LUS'):
        d = {k: schemes[s][k] - schemes['NDR(BW)'][k] for k in ('a', 'b', "b'", 'c')}
        r1, r2 = r_matrix(d)
        print(f"  {s}:  Delta<Q1> = {sp.collect(sp.simplify(r1), [Q1, Q2])}")
        print(f"        Delta<Q2> = {sp.collect(sp.simplify(r2), [Q1, Q2])}")
        fz = sp.factor(schemes[s]['c'] - schemes[s]['a'])
        print(f"        Fierz test  c1_c - c1_a = {fz}   (must vanish for Q+/- not to mix at O(a_s eps^0))")
    gw = schemes['GW']
    sol = sp.solve([gw['c'] - gw['a'], gw['b'] - schemes['NDR(BW)']['b']], [lam, tau], dict=True)
    print("\nGW family: (lambda, tau) reproducing BOTH Greek-projection coefficients:", sol)
    print("GW family: Fierz condition:", sp.factor(gw['c'] - gw['a']), "= 0")
    print("GW family: c1_b + c1_c =", sp.factor(gw['b'] + gw['c']), " (NDR: -12)")

    Qp, Qm = sp.symbols('Qp Qm')

    def pm(c):
        r1, r2 = r_matrix(c)
        to = {Q2: Qp + Qm, Q1: Qp - Qm}
        rp = sp.expand(((r2 + r1) / 2).subs(to)); rm = sp.expand(((r2 - r1) / 2).subs(to))
        f = lambda e: sp.collect(sp.factor_terms(sp.simplify(e)), [Qp, Qm])
        return f(rp), f(rm)

    ks = ('a', 'b', "b'", 'c')
    print("\nQ+- basis (Q+- = (Q2 +- Q1)/2), finite differences in units of a_s:")
    for (l_, t_) in ((1, 1), (1, 0), (0, 1), (0, 0), (1, sp.Rational(2, 3))):
        d = {k: (schemes['GW'][k] - schemes['NDR(BW)'][k]).subs({lam: l_, tau: t_}) for k in ks}
        rp, rm = pm(d)
        print(f"  GW(lambda={l_}, tau={t_}) - NDR(Greek):  D<Q+> = {rp};   D<Q-> = {rm}")
        if (l_, t_) == (1, sp.Rational(2, 3)):
            assert rp == 0 and rm == 0
    for t_ in (1, 0, 2):
        d = {k: (schemes['HV'][k] - schemes['NDR(BW)'][k]).subs(tau, t_) for k in ks}
        rp, rm = pm(d)
        print(f"  HV(tau={t_}) - NDR(Greek):  D<Q+> = {rp};   D<Q-> = {rm}")
    print("  (tau=2 is the Fierz-symmetric member for HV; no literature constant is compared here)")
    print("\nP-based (HV) versus Phat-based (GW) definition at equal (4-dim) index contraction, lambda = 0, any tau:")
    d = {k: sp.expand((schemes['GW'][k] - schemes['HV'][k]).subs(lam, 0)) for k in ks}
    r1, r2 = r_matrix(d)
    print(f"  c1 differences: {d}")
    print(f"  <Q1>^GW - <Q1>^HV = {sp.collect(sp.simplify(r1), [Q1, Q2])}   (LL part)")
    print(f"  <Q2>^GW - <Q2>^HV = {sp.collect(sp.simplify(r2), [Q1, Q2])}   (LL part)")
    print("  and HV additionally contains  (4n/(4 eps)) = -2 a_s x colour x [gbar P_+ (x) gbar P_- + gbar P_- (x) gbar P_+], absent in GW")
    assert d == {'a': -8, 'b': 0, "b'": 0, 'c': 0}
    print("\ndone")
