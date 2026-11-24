"""Track L2: mixed 4-dim / d-dim tensor and Dirac-trace algebra (pure python, coefficients in a flint mpoly ring).

Objects.  An index is ('i', n).  A vector is a tuple of (name, coefficient) pairs, e.g. vec(K=1, P=1) = k + p.
A metric pair is (t, a, b), t = 4 (barred metric) or 'D' (d-dimensional metric); a, b are indices or base vectors
(single names).  An expression is a dict {tuple(sorted pairs): coefficient}.  Contraction of a dummy index shared by
a 4-pair and a D-pair gives a 4-pair (barred index), as in calc/trackL/l_engine.wl (contractM).
Pairs of two base vectors are evaluated by a mode-dependent function `sp(t, a, b)` that returns a ring element or
None (None = keep the pair as a structural factor, used for one-loop tensor reduction)."""
from itertools import combinations


def idx(n):
    return ('i', n)


def isidx(a):
    return isinstance(a, tuple) and len(a) == 2 and a[0] == 'i'


def vec(**kw):
    return tuple(sorted((k, v) for k, v in kw.items() if v != 0))


class Alg:
    def __init__(self, ctx, sp, dimD):
        """ctx: flint mpoly context; sp(t, a, b) -> ring element or None; dimD: ring element for d"""
        self.ctx = ctx
        self.one = ctx.from_dict({}) + 1
        self.sp = sp
        self.dim = {4: self.one * 4, 'D': dimD}

    # -------------------------------------------------- construction
    def scalar(self, c):
        return {(): self.one * c}

    def pair(self, t, a, b):
        """metric pair with linear expansion of vector arguments"""
        A = [(a, 1)] if isidx(a) else list(a)
        B = [(b, 1)] if isidx(b) else list(b)
        out = {}
        for x, cx in A:
            for y, cy in B:
                self._addterm(out, self._mkpair(t, x, y), self.one * (cx * cy))
        return out

    def _mkpair(self, t, x, y):
        key = (x, y) if repr(x) <= repr(y) else (y, x)
        return (t,) + key

    @staticmethod
    def _addterm(out, p, c):
        """p: single pair or None (scalar) ; stores in canonical form"""
        k = (p,) if p is not None else ()
        v = out.get(k)
        v = c if v is None else v + c
        if v.is_zero():
            out.pop(k, None)
        else:
            out[k] = v

    def add(self, *es):
        out = {}
        for e in es:
            for k, v in e.items():
                w = out.get(k)
                w = v if w is None else w + v
                if w.is_zero():
                    out.pop(k, None)
                else:
                    out[k] = w
        return out

    def smul(self, e, c):
        if not hasattr(c, 'is_zero'):
            c = self.one * c
        if c.is_zero():
            return {}
        return {k: v * c for k, v in e.items()}

    def mul(self, *es):
        cur = {(): self.one}
        for e in es:
            nxt = {}
            for k1, v1 in cur.items():
                for k2, v2 in e.items():
                    k = tuple(sorted(k1 + k2, key=repr))
                    v = v1 * v2
                    w = nxt.get(k)
                    w = v if w is None else w + v
                    if w.is_zero():
                        nxt.pop(k, None)
                    else:
                        nxt[k] = w
            cur = self.contract(nxt)
        return cur

    # -------------------------------------------------- contraction
    def contract_term(self, pairs, coef):
        """returns list of (pairs, coef) fully contracted and with base-vector pairs evaluated"""
        pairs = list(pairs)
        changed = True
        while changed:
            changed = False
            # self-contraction
            for n, p in enumerate(pairs):
                if isidx(p[1]) and p[1] == p[2]:
                    coef = coef * self.dim[p[0]]
                    pairs.pop(n)
                    changed = True
                    break
            if changed:
                continue
            seen = {}
            for n, p in enumerate(pairs):
                for a in (p[1], p[2]):
                    if isidx(a):
                        if a in seen and seen[a] != n:
                            m = seen[a]
                            q = pairs[m]
                            t = 4 if (p[0] == 4 or q[0] == 4) else 'D'
                            x = p[2] if p[1] == a else p[1]
                            y = q[2] if q[1] == a else q[1]
                            newp = self._mkpair(t, x, y)
                            for j in sorted((n, m), reverse=True):
                                pairs.pop(j)
                            pairs.append(newp)
                            changed = True
                            break
                        seen[a] = n
                if changed:
                    break
        # evaluate base-vector pairs
        rest = []
        for p in pairs:
            if not isidx(p[1]) and not isidx(p[2]):
                v = self.sp(p[0], p[1], p[2])
                if v is None:
                    rest.append(p)
                else:
                    coef = coef * v
            else:
                rest.append(p)
        return tuple(sorted(rest, key=repr)), coef

    def contract(self, e):
        out = {}
        for k, v in e.items():
            k2, v2 = self.contract_term(k, v)
            if v2.is_zero():
                continue
            w = out.get(k2)
            w = v2 if w is None else w + v2
            if w.is_zero():
                out.pop(k2, None)
            else:
                out[k2] = w
        return out

    # -------------------------------------------------- Dirac trace (gamma5-even, tr 1 = 4)
    _pairings = {}

    @classmethod
    def pairings(cls, n):
        """list of (sign, [(i,j),...]) for the trace of n gamma matrices"""
        if n in cls._pairings:
            return cls._pairings[n]
        if n == 0:
            res = [(1, [])]
        elif n % 2:
            res = []
        else:
            res = []
            for j in range(1, n):
                sgn = (-1) ** (j - 1)
                rest = [i for i in range(1, n) if i != j]
                for s2, pl in cls.pairings(n - 2):
                    res.append((sgn * s2, [(0, j)] + [(rest[a], rest[b]) for a, b in pl]))
        cls._pairings[n] = res
        return res

    def trace(self, elems, t):
        """Tr[gamma(e1) ... gamma(en)], each e an index or a vector; metric type t; tr 1 = 4"""
        n = len(elems)
        out = {}
        for sgn, pl in self.pairings(n):
            term = {(): self.one * (4 * sgn)}
            for i, j in pl:
                term = self._mul_raw(term, self.pair(t, elems[i], elems[j]))
            for k, v in term.items():
                w = out.get(k)
                w = v if w is None else w + v
                if w.is_zero():
                    out.pop(k, None)
                else:
                    out[k] = w
        return self.contract(out)

    def _mul_raw(self, a, b):
        nxt = {}
        for k1, v1 in a.items():
            for k2, v2 in b.items():
                k = tuple(sorted(k1 + k2, key=repr))
                v = v1 * v2
                w = nxt.get(k)
                w = v if w is None else w + v
                if w.is_zero():
                    nxt.pop(k, None)
                else:
                    nxt[k] = w
        return nxt

    # -------------------------------------------------- vertices
    def v3(self, t, l1, l2, l3):
        """three-gluon vertex without g f^{abc}; legs (index, momentum vector), all momenta incoming"""
        (m1, k1), (m2, k2), (m3, k3) = l1, l2, l3
        d = lambda x, y: tuple(sorted(dict_sub(x, y).items()))
        return self.add(self.mul(self.pair(t, m1, m2), self.pair(t, m3, d(k1, k2))),
                        self.mul(self.pair(t, m2, m3), self.pair(t, m1, d(k2, k3))),
                        self.mul(self.pair(t, m3, m1), self.pair(t, m2, d(k3, k1))))

    def scalar_value(self, e):
        """expression with no structural pairs left -> ring element"""
        tot = self.one * 0
        for k, v in e.items():
            assert k == (), 'uncontracted structure: %s' % (k,)
            tot = tot + v
        return tot


def dict_sub(x, y):
    out = dict(x)
    for k, v in y:
        out[k] = out.get(k, 0) - v
    return {k: v for k, v in out.items() if v != 0}


def vadd(*vs, coeffs=None):
    out = {}
    for n, v in enumerate(vs):
        c = 1 if coeffs is None else coeffs[n]
        for k, a in v:
            out[k] = out.get(k, 0) + c * a
    return tuple(sorted((k, a) for k, a in out.items() if a != 0))


def vneg(v):
    return tuple((k, -a) for k, a in v)
