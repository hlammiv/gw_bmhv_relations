"""
Referee (refM5), item (a), one loop: the EXACT BMHV right-handed triangle at finite q, by Feynman
parameters, independent of calc/trackM5 (no import, no region expansion, no Forcer).

Euclidean.  p = (0,0,0,1), q = (b,0,0,a): a = p.q, s^2 = q^2 = a^2 + b^2.
Ordering V1 V2 V3 (E1 E2 E3 and E1 E3 E2), trace  (1/2) Tr4[V1 kb1 V2 kb2 V3 kb3 g5],
k_{i-1} = k_i + pin(V_i), pin(E1) = p, pin(E2) = q, pin(E3) = -p-q, k3 = l.
BMHV right-handed loop: numerators are bar (4-dim) momenta, denominators d-dimensional.
Feynman parameters: k_i = l' + c_i (c_i 4-dim), l'bar^a l'bar^b -> gbar^{ab} l'^2/d.
  I = e^{ep gE} * 2 * Int_simplex [ N0 Gamma(1+ep)/2 Delta^{-1-ep} + N2 Gamma(ep)/4 Delta^{-ep} ]
N0: all k_i -> c_i;  N2: sum over pairs of lines (k_i, k_j) -> (gamma^al, gamma_al), al in 4 dims.
Projection P = eps_{mu1 mu3 p q} q_nu Gamma^{mu1 nu mu3};  Ktil = C P / b^2 (G = b^2 for p^2 = 1),
C fixed by Ktil(q->0, ep^0) = 4/3.
Outputs Ktil at ep^-1, ep^0, ep^1 for several finite q, and the comparison with the worker's
small-q series at ep^1 (Minkowski pq = -a, qq = -s^2).
"""
import itertools
import mpmath as mp
import sympy as sp

mp.mp.dps = 15
I = sp.I
# Euclidean Dirac matrices (chiral basis)
s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -I], [I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
Z = sp.zeros(2); E2 = sp.eye(2)


def blk(a, b, c, d):
    return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))


g = [blk(Z, -I*s, I*s, Z) for s in (s1, s2, s3)] + [blk(Z, E2, E2, Z)]
g5 = g[0]*g[1]*g[2]*g[3]
for m in range(4):
    for n in range(4):
        assert g[m]*g[n] + g[n]*g[m] == (2 if m == n else 0)*sp.eye(4)


def slash(v):
    return sum((v[m]*g[m] for m in range(4)), sp.zeros(4))


def levi(*ix):
    return sp.LeviCivita(*ix)


x1, x2, x3, a, b = sp.symbols('x1 x2 x3 a b', real=True)
p = sp.Matrix([0, 0, 0, 1]); q = sp.Matrix([b, 0, 0, a])
PIN = {"E1": p, "E2": q, "E3": -p - q}


def integrand(seq):
    """returns (f0, f2, Delta): projected numerators, polynomials in x's, a, b."""
    al = [x1, x2, x3]
    k = {3: sp.zeros(4, 1)}
    k[2] = k[3] + PIN[seq[2]]
    k[1] = k[2] + PIN[seq[1]]
    assert sp.simplify(k[1] + PIN[seq[0]] - k[3]) == sp.zeros(4, 1)
    R = sum((al[i - 1]*k[i] for i in (1, 2, 3)), sp.zeros(4, 1))
    Delta = sp.expand(sum(al[i - 1]*(k[i].T*k[i])[0] for i in (1, 2, 3)) - (R.T*R)[0])
    c = {i: k[i] - R for i in (1, 2, 3)}
    # projector: Pr = eps_{mu1 mu3 p q} q_nu, vertex gamma for leg: E1 -> mu1, E2 -> nu(q), E3 -> mu3
    f0 = 0; f2 = 0
    for m1 in range(4):
        for m3 in range(4):
            w = sum(levi(m1, m3, A, B)*p[A]*q[B] for A in range(4) for B in range(4))
            if w == 0:
                continue
            V = {"E1": g[m1], "E2": slash(q), "E3": g[m3]}
            # N0
            M = sp.eye(4)
            for i, vname in enumerate(seq, start=1):
                M = M*V[vname]*slash(c[i])
            f0 += w*sp.Rational(1, 2)*(M*g5).trace()
            # N2: pairs of lines
            for (i, j) in itertools.combinations((1, 2, 3), 2):
                for alp in range(4):
                    M = sp.eye(4)
                    for t, vname in enumerate(seq, start=1):
                        M = M*V[vname]*(g[alp] if t in (i, j) else slash(c[t]))
                    f2 += w*sp.Rational(1, 2)*(M*g5).trace()
    return sp.expand(f0), sp.expand(f2), Delta


def run():
    seqs = [["E1", "E2", "E3"], ["E1", "E3", "E2"]]
    F0 = 0; F2 = 0; D = {}
    parts = []
    for s in seqs:
        f0, f2, De = integrand(s)
        parts.append((f0, f2, De))
    return parts


def num_int(parts, av, bv, order):
    """Ktil-unnormalized P / b^2 coefficients at ep^-1, ep^0, ep^1 (numerical)."""
    gE = mp.euler
    out = {-1: mp.mpf(0), 0: mp.mpf(0), 1: mp.mpf(0)}
    for f0, f2, De in parts:
        f0n = sp.lambdify((x1, x2, x3), f0.subs({a: av, b: bv}), "mpmath")
        f2n = sp.lambdify((x1, x2, x3), f2.subs({a: av, b: bv}), "mpmath")
        Dn = sp.lambdify((x1, x2, x3), De.subs({a: av, b: bv}), "mpmath")

        def over(fun):
            # simplex: x1 = u, x2 = (1-u) v, x3 = (1-u)(1-v)
            return mp.quad(lambda u, v: (1 - u)*fun(u, (1 - u)*v, (1 - u)*(1 - v)), [0, 1], [0, 1])
        # coefficients:  2 e^{ep gE} [ Gamma(1+ep)/2 f0 D^{-1-ep} + Gamma(ep)/4 f2 D^{-ep} ]
        # e^{ep gE}Gamma(1+ep) = 1 + ep^2 pi^2/12 + ...;  e^{ep gE}Gamma(ep) = 1/ep + ep pi^2/12 + ...
        A0 = over(lambda *x: f0n(*x)/Dn(*x))
        A1 = over(lambda *x: -f0n(*x)*mp.log(Dn(*x))/Dn(*x))
        B0 = over(lambda *x: f2n(*x))
        B1 = over(lambda *x: -f2n(*x)*mp.log(Dn(*x)))
        B2 = over(lambda *x: f2n(*x)*mp.log(Dn(*x))**2/2)
        out[-1] += B0/2
        out[0] += A0 + B1/2
        out[1] += A1 + B2/2 + (mp.pi**2/12)*B0/2
    return {k: v/bv**2 for k, v in out.items()}


if __name__ == "__main__":
    parts = run()
    # exact checks: f0, f2 are divisible structure; print polynomial sizes
    for f0, f2, De in parts:
        print("Delta =", sp.factor(De))
    # normalization from small q
    pts = [(mp.mpf('0.0'), mp.mpf('1e-3')), (mp.mpf('0.3'), mp.mpf('0.4')), (mp.mpf('-0.5'), mp.mpf('0.2')),
           (mp.mpf('1.0'), mp.mpf('1.0')), (mp.mpf('0.1'), mp.mpf('0.1')), (mp.mpf('0.05'), mp.mpf('0.02')),
           (mp.mpf('-2.0'), mp.mpf('3.0'))]
    res = {}
    for av, bv in pts:
        res[(av, bv)] = num_int(parts, av, bv, 1)
    r0 = res[pts[0]]
    C = mp.mpf(4)/3/r0[0]
    print("C =", C)
    print("%8s %8s | %14s %14s %14s | %14s" % ("a", "b", "ep^-1", "ep^0", "ep^1", "worker ep^1 series"))
    for (av, bv), r in res.items():
        s2 = av**2 + bv**2
        # worker: (26 + 12 pq + 8 pq^2 + 11 qq - 6 Lq qq)/9, pq = -a, qq = -s2, Lq = ln s2
        wk = (26 - 12*av + 8*av**2 - 11*s2 + 6*s2*mp.log(s2))/9
        print("%8s %8s | %14.10f %14.10f %14.10f | %14.10f" % (mp.nstr(av, 3), mp.nstr(bv, 3), C*r[-1], C*r[0], C*r[1], wk))
