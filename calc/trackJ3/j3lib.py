"""Track J3 library: exact one-loop heavy-mass Taylor coefficients in d = 4 or d = 2 (Euclidean).

Conventions (as Track J): hermitian gamma, g5 = g1 g2 g3 g4 (4D), g5 = -i g1 g2 (2D); P_{R,L} = (1 +- g5)/2.
D = gamma.(d + i A Q) + m,  S(k) = (m - i kslash)/(k^2 + m^2),  W = -ln det D,  m = 1.
Current j_mu(x) = dW/dA_mu(x) has the kernel (A(x) = int_p e^{ipx} A(p))
    K_{mu;nu_1..nu_r}(p_1..p_r) = -(-1)^r int_k tr[ G_0 S(k+P_1) G_1 S(k+P_2) ... G_r S(k) ],
    G_0 = i gamma_mu Q_0, G_j = i gamma_{nu_j} Q, P_j = p_j + ... + p_r,
summed over the orderings of the r legs (Bose symmetrization).  Only the Taylor coefficient of the
requested total degree in the external momenta is kept; with m = 1 and the degree equal to the
mass dimension of the kernel this is the m^0 coefficient.  Angular average in d dimensions is exact;
the radial integral is done on the *summed* integrand (individual terms may diverge; a log
divergence that does not cancel raises an error).  Results in units 1/(16 pi^2) (4D), 1/(4 pi) (2D).
Arithmetic is exact (Gaussian rationals, sympy sparse polynomial ring).
"""
import itertools
from fractions import Fraction
from sympy import QQ_I, QQ, ring, Rational, I, Symbol, expand, sympify


def fr(a, b=1):
    """exact rational a/b as a Gaussian rational (note: QQ_I(a, b) means a + b i)"""
    return QQ_I(QQ(a, b), 0)

NEXT = 3   # number of external momenta that get symbols (p, q, r)


class Engine:
    def __init__(self, d):
        assert d in (2, 4)
        self.d = d
        names = [f'k{i}' for i in range(d)] + ['u'] + [f'{c}{i}' for c in 'pqr'[:NEXT] for i in range(d)] + ['yR', 'yL']
        self.R, *gens = ring(','.join(names), QQ_I)
        self.k = gens[:d]; self.u = gens[d]
        ext = gens[d + 1:d + 1 + NEXT * d]
        self.ext = [ext[i * d:(i + 1) * d] for i in range(NEXT)]
        self.yR, self.yL = gens[-2], gens[-1]
        self.extgens = set(ext)
        one, zero, i_ = self.R(1), self.R(0), self.R(QQ_I(0, 1))
        if d == 4:
            s = [[[zero, one], [one, zero]], [[zero, -i_], [i_, zero]], [[one, zero], [zero, -one]]]
            def blk(a, b):  # [[0,a],[b,0]]
                M = [[zero] * 4 for _ in range(4)]
                for r in range(2):
                    for c in range(2):
                        M[r][c + 2] = a[r][c]; M[r + 2][c] = b[r][c]
                return M
            id2 = [[one, zero], [zero, one]]
            g = [blk([[-i_ * x for x in row] for row in s[j]], [[i_ * x for x in row] for row in s[j]]) for j in range(3)]
            g.append(blk(id2, id2))
            g5 = self.mul(self.mul(g[0], g[1]), self.mul(g[2], g[3]))
        else:
            g = [[[zero, one], [one, zero]], [[zero, -i_], [i_, zero]]]
            g5 = self.scal(-i_, self.mul(g[0], g[1]))
        self.g, self.g5 = g, g5
        self.n = len(g5)
        self.one = [[one if r == c else zero for c in range(self.n)] for r in range(self.n)]
        self.PR = self.scal(self.R(fr(1, 2)), self.add(self.one, g5))
        self.PL = self.scal(self.R(fr(1, 2)), self.add(self.one, self.scal(-one, g5)))
        self._check_clifford()

    # --- matrix helpers -------------------------------------------------------------------------
    def mul(self, A, B):
        n = len(A)
        return [[sum((A[r][j] * B[j][c] for j in range(n)), self.R(0)) for c in range(n)] for r in range(n)]

    def add(self, A, B):
        return [[a + b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]

    def scal(self, s, A):
        return [[s * a for a in row] for row in A]

    def tr(self, A):
        return sum((A[i][i] for i in range(len(A))), self.R(0))

    def _check_clifford(self):
        d = self.d
        for a in range(d):
            for b in range(d):
                ac = self.add(self.mul(self.g[a], self.g[b]), self.mul(self.g[b], self.g[a]))
                exp = self.scal(self.R(2 if a == b else 0), self.one)
                assert ac == exp
        g5sq = self.mul(self.g5, self.g5)
        assert g5sq == self.one
        if d == 4:
            t = self.tr(self.mul(self.g5, self.mul(self.mul(self.g[0], self.g[1]), self.mul(self.g[2], self.g[3]))))
            assert t == self.R(4)             # tr g5 g1 g2 g3 g4 = 4 eps_1234
        else:
            t = self.tr(self.mul(self.g5, self.mul(self.g[0], self.g[1])))
            assert t == self.R(QQ_I(0, 2))    # tr g5 g1 g2 = 2 i eps_12

    def slash(self, v):
        M = [[self.R(0)] * self.n for _ in range(self.n)]
        for a in range(self.d):
            M = self.add(M, self.scal(v[a], self.g[a]))
        return M

    # --- propagator Taylor series ---------------------------------------------------------------
    def dk(self, poly, a):
        """d/dk_a acting on a ring element with u = 1/(k^2+1):  du/dk_a = -2 k_a u^2."""
        return poly.diff(self.k[a]) + poly.diff(self.u) * (-2 * self.k[a] * self.u ** 2)

    def S_series(self, P, order):
        """S(k+P) = sum_{n<=order} (P.d)^n S(k)/n!, P a list of d ring elements (linear in ext momenta)."""
        i_ = self.R(QQ_I(0, 1))
        S0 = self.add(self.one, self.scal(-i_, self.slash(self.k)))
        S0 = self.scal(self.u, S0)
        terms = [S0]
        cur = S0
        fact = 1
        for n in range(1, order + 1):
            nxt = [[sum((P[a] * self.dk(cur[r][c], a) for a in range(self.d)), self.R(0)) for c in range(self.n)] for r in range(self.n)]
            fact *= n
            cur = nxt
            terms.append(self.scal(self.R(fr(1, fact)), nxt))
        out = terms[0]
        for t in terms[1:]:
            out = self.add(out, t)
        return out

    # --- integration ------------------------------------------------------------------------------
    def ext_degree(self, mono_exps):
        d = self.d
        return sum(mono_exps[d + 1:d + 1 + NEXT * d])

    def integrate(self, poly, degree):
        """Keep the terms of total external degree `degree`; angular average and radial integral."""
        d = self.d
        buckets = {}
        for exps, c in poly.terms():
            if self.ext_degree(exps) != degree:
                continue
            ka = exps[:d]
            if any(e % 2 for e in ka):
                continue
            n2 = sum(ka) // 2
            num = 1
            for e in ka:
                num *= dfact(e - 1)
            den = 1
            for j in range(n2):
                den *= (d + 2 * j)
            ang = Fraction(num, den)
            un = exps[d]
            key = exps[d + 1:]
            # radial weight K^{d/2-1} * K^{n2} * u^{un}
            buckets.setdefault(key, {})
            kk = (d // 2 - 1 + n2, un)
            buckets[key][kk] = buckets[key].get(kk, 0) + c * fr(ang.numerator, ang.denominator)
        res = {}
        for key, terms in buckets.items():
            val = radial(terms)
            if val != QQ_I(0) and val != 0:
                res[key] = val
        return res

    def to_sympy(self, res):
        names = [f'{c}{i}' for c in 'pqr'[:NEXT] for i in range(self.d)] + ['yR', 'yL']
        syms = [Symbol(n) for n in names]
        out = 0
        for key, val in res.items():
            term = sympify(val.x) + I * sympify(val.y) if hasattr(val, 'x') else sympify(val)
            for s, e in zip(syms, key):
                term *= s ** e
            out += term
        return expand(out)

    # --- kernels ----------------------------------------------------------------------------------
    def kernel(self, Q0, Qs, mu, nus, moms, degree, order_cap=None, shift=None):
        """returns the raw integrand (ring element); integrate differences with self.integrate(., degree)"""
        """Ordered-leg sum of -(-1)^r tr[G0 S(k+P1) G1 ... Gr S(k)] Taylor coefficient of given degree.
        Q0: charge matrix at the current vertex; Qs: list of charge matrices for the legs (same length as nus);
        moms: list of momentum labels (indices into self.ext) for the legs.  Sums over leg orderings."""
        r = len(nus)
        i_ = self.R(QQ_I(0, 1))
        G0 = self.scal(i_, self.mul(self.g[mu], Q0))
        total = self.R(0)
        order = degree if order_cap is None else order_cap
        for perm in itertools.permutations(range(r)):
            legs = [perm[j] for j in range(r)]
            # momenta P_j = sum_{l>=j} p_{legs[l]}
            Ps = []
            for j in range(r):
                P = [self.R(0)] * self.d
                for l in range(j, r):
                    P = [P[a] + self.ext[moms[legs[l]]][a] for a in range(self.d)]
                if shift is not None:
                    P = [P[a] + shift[a] for a in range(self.d)]
                Ps.append(P)
            M = G0
            for j in range(r):
                M = self.mul(M, self.S_series(Ps[j], order))
                M = self.mul(M, self.scal(i_, self.mul(self.g[nus[legs[j]]], Qs[legs[j]])))
            if shift is None:
                M = self.mul(M, self.S_series([self.R(0)] * self.d, 0))
            else:
                M = self.mul(M, self.S_series(shift, order))
            t = self.tr(M)
            total += t
        sign = -1 if r % 2 == 0 else 1     # -(-1)^r
        return total * sign


def dfact(n):
    out = 1
    while n > 1:
        out *= n; n -= 2
    return out


def radial(terms):
    """int_0^inf dK sum c * K^a/(K+1)^b, exact; raises if not convergent."""
    from sympy import Poly, symbols, binomial
    if not terms:
        return 0
    N = max(b for (a, b) in terms)
    # numerator in t = K+1: sum c (t-1)^a t^{N-b}
    coeffs = {}
    for (a, b), c in terms.items():
        for j in range(a + 1):
            r = j + N - b
            coeffs[r] = coeffs.get(r, 0) + c * fr(int(binomial(a, j)) * (-1) ** (a - j))
    val = 0
    for r, c in coeffs.items():
        if c == QQ_I(0):
            continue
        if r >= N - 1:
            raise ValueError(f"divergent radial integral: t^{r - N} coefficient {c}")
        val += c * fr(1, N - 1 - r)
    return val
