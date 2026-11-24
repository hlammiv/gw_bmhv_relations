"""refL10: referee code for GG5 (M_bh at general xi).  Written from scratch; imports nothing from calc/trackL*/refL9.

FORM text builders with SPLIT indices: every full d-dim Lorentz index X is represented by a barred component bX
(FORM dimension 4) and a hat component hX (FORM dimension mh).  A full metric is d_(bX,bY)+d_(hX,hY); a full momentum
q^X is qbar(bX) + qhat(hX).  Vectors: kb, kh (outer loop momentum k = kb + kh), p (external, purely barred),
lb (inner fermion-loop momentum; only its barred part ever appears).  Fermion vertices/propagators are barred.

Feynman rules: Minkowski, Peskin conventions (couplings stripped):
  gluon propagator   -i [g - (1-xi) q q / q^2] / q^2
  3-gluon vertex     f^{abc} [g^{mu nu}(k1-k2)^rho + g^{nu rho}(k2-k3)^mu + g^{rho mu}(k3-k1)^nu], all momenta incoming
  4-gluon vertex     -i [f^{abe}f^{cde}(g13 g24 - g14 g23) + f^{ace}f^{bde}(g12 g34 - g14 g23) + f^{ade}f^{bce}(g12 g34 - g13 g24)]
  ghost              propagator i/q^2, vertex -f^{abc} pout^mu (a = outgoing antighost, b = gluon, c = incoming ghost)
  fermion (R-handed, BMHV): vertex i gammabar^mu T^a P_R, propagator i qslash/q^2 -> numerator qbar-slash;
                     loop (-1) Tr[..P_R] -> (-1)(1/2) Tr[..] (gamma5 part vanishes in our projections, see report)
  loop measure       int d^dk/(2pi)^d -> i * a * [e^{gamma ep} int d^dk/(i pi^{d/2})]  (MSbar, mu-bar = 1)
BM 2004.14398 one-loop S2 counterterms (eqs. SingularCT1Loop_NoScalarContrib, FiniteCT1Loop), units a S2:
  S_sct ⊃ -(2/3ep)(Sbar_GG + Sbar_GGG) - (1/3ep) int (1/2) Gbar dhat^2 Gbar ;  S_fct ⊃ (1/6)(5 S_GG + S_GGG - int G d^2 G) (4-dim)
  -> GG vertex  i[(2/(3ep) - cT) (gbar qbar^2 - qbar qbar) + ce/(3ep) gbar qhat^2 + (1/3) gbar qbar^2]   (BM: cT=5/6, ce=1)
  -> GGG vertex (-2/(3ep) + c3) x barred tree   (BM: c3 = 1/6)
"""

# a momentum is a dict {'k': c, 'p': c}
def _lin(q, comp):
    """barred / hat FORM vector expression of momentum q (dict) ; returns list of (coef, vector)"""
    out = []
    for v, c in q.items():
        if c == 0:
            continue
        if comp == 'b':
            out.append((c, {'k': 'kb', 'p': 'p', 'l': 'lb'}[v]))
        else:
            if v == 'k':
                out.append((c, 'kh'))
            # p, l have no hat part (l: only barred part enters, fermion lines)
    return out


REG = set()   # FORM index names used
FULL = set()  # names of full (split) internal indices
ASSIGN = None # name -> 'b'|'h' : component choice for each full index (None: both)


class Idx:
    """an index label. kind: 'full' (both comps), 'bar' (barred only), 'hat' (hat only),
    'pvec' (barred, contracted with external p), 'hext' (hat, shared external name)"""
    def __init__(self, name, kind='full'):
        self.name, self.kind = name, kind
        if kind == 'full':
            FULL.add(name)

    def comp(self, c):
        r = self._comp(c)
        if r is not None and r != 'p':
            REG.add(r)
        return r

    def _comp(self, c):
        k = self.kind
        if k == 'full':
            if ASSIGN is not None and ASSIGN[self.name] != c:
                return None
            return ('b' if c == 'b' else 'h') + self.name
        if k == 'bar':
            return 'b' + self.name if c == 'b' else None
        if k == 'hat':
            return 'h' + self.name if c == 'h' else None
        if k == 'pvec':
            return 'p' if c == 'b' else None
        if k == 'hext':
            return 'hE' if c == 'h' else None
        raise ValueError(k)


def fnum(c):
    from fractions import Fraction
    c = Fraction(c)
    return '(%d)' % c.numerator if c.denominator == 1 else '(%d/%d)' % (c.numerator, c.denominator)


def metric(A, B, comps=('b', 'h')):
    terms = []
    for c in comps:
        a, b = A.comp(c), B.comp(c)
        if a is not None and b is not None:
            terms.append('d_(%s,%s)' % (a, b))
    return '(' + ('+'.join(terms) if terms else '0') + ')'


def mom(q, A, comps=('b', 'h')):
    terms = []
    for c in comps:
        a = A.comp(c)
        if a is None:
            continue
        for co, v in _lin(q, c):
            terms.append('%s*%s(%s)' % (fnum(co), v, a))
    return '(' + ('+'.join(terms) if terms else '0') + ')'


def msub(q1, q2):
    keys = set(q1) | set(q2)
    return {k: q1.get(k, 0) - q2.get(k, 0) for k in keys}


def neg(q):
    return {k: -v for k, v in q.items()}


def V3(A, qa, B, qb, C, qc, comps=('b', 'h')):
    """Lorentz part of the 3-gluon vertex, legs (A,qa),(B,qb),(C,qc) incoming; colour f^{abc} stripped"""
    return '(%s*%s + %s*%s + %s*%s)' % (metric(A, B, comps), mom(msub(qa, qb), C, comps),
                                        metric(B, C, comps), mom(msub(qb, qc), A, comps),
                                        metric(C, A, comps), mom(msub(qc, qa), B, comps))


def V4(A, B, C, D):
    """Lorentz parts of the 4-gluon vertex (legs 1..4), three colour structures; each multiplied by -i"""
    g = metric
    s1 = '(-i_)*(%s*%s - %s*%s)' % (g(A, C), g(B, D), g(A, D), g(B, C))   # f^{12e} f^{34e}
    s2 = '(-i_)*(%s*%s - %s*%s)' % (g(A, B), g(C, D), g(A, D), g(B, C))   # f^{13e} f^{24e}
    s3 = '(-i_)*(%s*%s - %s*%s)' % (g(A, B), g(C, D), g(A, C), g(B, D))   # f^{14e} f^{23e}
    return s1, s2, s3


def prop(A, B, q, den):
    """-i P(q)^{AB}/q^2 ; den = FORM symbol of 1/q^2"""
    return '(-i_)*%s*(%s - (1-xi)*%s*%s*%s)' % (den, metric(A, B), mom(q, A), mom(q, B), den)


def ct_gg(A, B, q):
    """BM one-loop S2 GG counterterm vertex (units a S2), only barred indices + qhat^2 factor"""
    gb = metric(A, B, ('b',))
    qbA, qbB = mom(q, A, ('b',)), mom(q, B, ('b',))
    # qbar^2 and qhat^2 as FORM expressions
    lb_, lh_ = _lin(q, 'b'), _lin(q, 'h')
    qb2 = '(' + ('+'.join('%s*%s*%s.%s' % (fnum(c1), fnum(c2), v1, v2) for c1, v1 in lb_ for c2, v2 in lb_) or '0') + ')'
    qh2 = '(' + ('+'.join('%s*%s*%s.%s' % (fnum(c1), fnum(c2), v1, v2) for c1, v1 in lh_ for c2, v2 in lh_) or '0') + ')'
    return 'i_*((2/3/ep-cT)*(%s*%s - %s*%s) + ce/3/ep*%s*%s + 1/3*%s*%s)' % (gb, qb2, qbA, qbB, gb, qh2, gb, qb2)
