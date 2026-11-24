"""Two-point diagrams (one and two loops) with explicit Feynman rules, both schemes.

Minkowski rules: fermion i qslash/q^2 (d-dim in both schemes), vertex i g T^a gamma^mu P_R (BMHV: gammabar), gluon
-i[g - (1-xi) q q/q^2]/q^2, three-gluon g f^{abc}[...] (all momenta incoming), ghost i/q^2 with vertex -g f^{abc} p_out^mu.
Wick rotation: each loop gives i; per loop g^2 int d^dk/(2pi)^d -> i a e^{gamma eps} int d^dk_E/pi^{d/2}
(dimensionless quantities: all dot products may be continued without sign).
Fermion: sum of 1PI diagrams = i s pbarslash P_R  ->  s = tr(I pbarslash)/(2 i p^2).
Gluon:   I^{mu nu} = i[T(pp - p^2 g) + N pp]  (barred external indices in BMHV).
Colour is stripped and returned as a dict over colour structures.
"""
from fractions import Fraction as Fr
from algebra import (T, prod, scal, trace, gluon_prop, three_gluon, gg_ct, new_idx, dvec, vadd, vsub, vneg,
                     K, Lv, P, pconst, pmul, padd, ETA)

ZERO = (0, 0, 0)


def fp(q):
    """fermion propagator factor (i, 1/q^2) ; the slash goes into the trace"""
    return [T(pconst(1), 1, [], [], dvec(q, 1))]


def vtx():
    return [T(pconst(1), 1)]


def ext_fermion(bmhv):
    """1/(2 i p^2) and the 1/2 of P_R in tr(... P_R)"""
    return [T(pconst(Fr(1, 4)), -1, [], [], (0, 0, 0, 0, 0, 1))]


def wick(n):
    return [T(pconst(1), n)]


def poly_xi(c0, c1):
    """c0 + c1*xi with xi = 1 - eta"""
    return padd(pconst(Fr(c0) + Fr(c1)), {(0, 1): -Fr(c1)} if c1 != 0 else {})


# ======================================================== fermion self-energy
def fermion_oneloop(bmhv, insert=None, coef=None):
    """one-loop SE; insert in {None,'kin','vtx','glue'} with counterterm coefficient poly"""
    a, b = new_idx("a"), new_idx("b")
    q = vsub(P, K)
    if insert is None:
        el = [("s", P), ("i", a), ("s", q), ("i", b)]
        fac = [fp(q), vtx(), vtx(), gluon_prop(a, b, K)]
    elif insert == "kin":   # i c qslash(bar) between two propagators
        el = [("s", P), ("i", a), ("s", q), ("s", q), ("s", q), ("i", b)]
        fac = [fp(q), fp(q), [T(coef, 1)], vtx(), vtx(), gluon_prop(a, b, K)]
    elif insert == "vtx":   # both vertices
        el = [("s", P), ("i", a), ("s", q), ("i", b)]
        fac = [fp(q), [T(pmul(coef, pconst(2)), 1)], vtx(), gluon_prop(a, b, K)]
    elif insert == "glue":
        a2, b2 = new_idx("c"), new_idx("d")
        el = [("s", P), ("i", a), ("s", q), ("i", b)]
        fac = [fp(q), vtx(), vtx(), gluon_prop(a, a2, K), gg_ct(a2, b2, K, "T", coef), gluon_prop(b2, b, K)]
    tr = trace(el, bmhv)
    return prod(tr, *fac, ext_fermion(bmhv), wick(1))


def fermion_rainbow(bmhv):
    al, alp, be, bep = [new_idx(x) for x in "ABCD"]
    q1, q2 = vsub(P, K), vsub(P, Lv)
    el = [("s", P), ("i", al), ("s", q1), ("i", be), ("s", q2), ("i", bep), ("s", q1), ("i", alp)]
    fac = [fp(q1), fp(q2), fp(q1)] + [vtx()] * 4 + [gluon_prop(al, alp, K), gluon_prop(be, bep, vsub(Lv, K))]
    return prod(trace(el, bmhv), *fac, ext_fermion(bmhv), wick(2))


def fermion_crossed(bmhv):
    al, alp, be, bep = [new_idx(x) for x in "ABCD"]
    # string out->in: [D: beta] S(l) [C: alpha] S(l-k) [B: beta'] S(p-k) [A: alpha']
    el = [("s", P), ("i", be), ("s", Lv), ("i", al), ("s", vsub(Lv, K)), ("i", bep), ("s", vsub(P, K)), ("i", alp)]
    fac = [fp(Lv), fp(vsub(Lv, K)), fp(vsub(P, K))] + [vtx()] * 4 + [gluon_prop(al, alp, K),
                                                                     gluon_prop(be, bep, vsub(P, Lv))]
    return prod(trace(el, bmhv), *fac, ext_fermion(bmhv), wick(2))


def fermion_3g(bmhv):
    """[C: gamma'] S(p-l) [B: beta'] S(p-k) [A: alpha'];  gluons k (A), l-k (B), -l (C) into the vertex.
    colour T^c T^b T^a f^{abc} = -(i/2) C_A C_2 is included here (factor -1/2 and i)."""
    a, ap, b, bp, c, cp = [new_idx(x) for x in "abcdef"]
    g1, g2, g3 = K, vsub(Lv, K), vneg(Lv)
    el = [("s", P), ("i", cp), ("s", vsub(P, Lv)), ("i", bp), ("s", vsub(P, K)), ("i", ap)]
    fac = [fp(vsub(P, Lv)), fp(vsub(P, K))] + [vtx()] * 3 + [
        gluon_prop(ap, a, g1), gluon_prop(bp, b, g2), gluon_prop(cp, c, g3),
        three_gluon(a, g1, b, g2, c, g3), [T(pconst(Fr(-1, 2)), 1)]]
    return prod(trace(el, bmhv), *fac, ext_fermion(bmhv), wick(2))


def ym_insertion(mu, nu, kmom, loopmom):
    """one-loop Yang-Mills self-energy  i Pi_YM^{mu nu}(k) (colour C_A delta stripped), gluon + ghost loops.
    k flows in at mu-side vertex U and out at nu-side vertex W; loop momentum `loopmom`."""
    out = []
    # gluon loop, symmetry 1/2; U legs (mu,k),(r,-l),(s,-(k-l)); W legs (nu,-k),(r',l),(s',k-l); colour f^{acd} f^{bcd}
    r, s, rp, sp_ = [new_idx(x) for x in "rsuv"]
    l = loopmom
    kl = vsub(kmom, l)
    out += prod(three_gluon(mu, kmom, r, vneg(l), s, vneg(kl)), three_gluon(nu, vneg(kmom), rp, l, sp_, kl),
                gluon_prop(r, rp, l), gluon_prop(s, sp_, kl), scal(Fr(1, 2)))
    # ghost loop: -1 (loop) * (-g)^2 * colour f^{c1 a c2} f^{c2 b c1} = -C_A ; props i/l^2, i/(l-k)^2
    # vertex U: outgoing ghost momentum l (index mu); vertex W: outgoing ghost momentum l-k (index nu)
    out += prod([T(pconst(1), 2, [("v", l, mu, False), ("v", vsub(l, kmom), nu, False)], [],
                   tuple(x + y for x, y in zip(dvec(l), dvec(kl))))], scal(1))   # (-1)(+1)(-1)(i^2) = -1*... see below
    return out


def fermion_glue_ym(bmhv):
    a, ap, b, bp = [new_idx(x) for x in "abcd"]
    q = vsub(P, K)
    el = [("s", P), ("i", a), ("s", q), ("i", b)]
    fac = [fp(q), vtx(), vtx(), gluon_prop(a, ap, K), gluon_prop(bp, b, K)]
    ins = ym_insertion(ap, bp, K, Lv)
    return prod(trace(el, bmhv), *fac, ins, ext_fermion(bmhv), wick(2))


# ======================================================== gluon self-energy
def ext_gluon(bmhv, mu, nu, which):
    """projector: 'P1' gbar_{mu nu} (BMHV) / g_{mu nu} (NDR); 'P2' p_mu p_nu ; with the 1/(i p^2) or 1/(i p^4)"""
    if which == "P1":
        return [T(pconst(1), -1, [("g", mu, nu, bmhv)], [], (0, 0, 0, 0, 0, 1))]
    return [T(pconst(1), -1, [("v", P, mu, bmhv), ("v", P, nu, bmhv)], [], (0, 0, 0, 0, 0, 2))]


def floop(n):
    """fermion loop: -1, and 1/2 from P_R"""
    return scal(Fr(-1, 2))


def gluon_fermion_oneloop(bmhv, which, vct=None):
    mu, nu = new_idx("m"), new_idx("n")
    el = [("i", mu), ("s", vsub(K, P)), ("i", nu), ("s", K)]
    c = vct if vct is not None else pconst(1)
    fac = [fp(vsub(K, P)), fp(K), vtx(), [T(c, 1)]]
    if vct is not None:
        fac.append(scal(2))
    return prod(trace(el, bmhv), *fac, floop(2), ext_gluon(bmhv, mu, nu, which), wick(1))


def gluon_ym_oneloop(bmhv, which):
    mu, nu = new_idx("m"), new_idx("n")
    ins = ym_insertion(mu, nu, P, K)
    return prod(ins, ext_gluon(bmhv, mu, nu, which), wick(1))


def gluon_class_i(bmhv, which):
    """fermion loop a->y->b->z, internal gluon y-z ; colour CA part -1/2 C_A S_2 (factor -1/2 here)"""
    mu, nu, r, s = [new_idx(x) for x in "mnrs"]
    f1, f2, f3, f4 = K, Lv, vsub(Lv, P), vsub(K, P)
    el = [("i", mu), ("s", f4), ("i", s), ("s", f3), ("i", nu), ("s", f2), ("i", r), ("s", f1)]
    fac = [fp(f1), fp(f2), fp(f3), fp(f4)] + [vtx()] * 4 + [gluon_prop(r, s, vsub(K, Lv)), scal(Fr(-1, 2))]
    return prod(trace(el, bmhv), *fac, floop(4), ext_gluon(bmhv, mu, nu, which), wick(2))


def gluon_class_ii(bmhv, which):
    """triangle a->y->z->a (f1=k, f2=k-l, f3=k-p), gluons l (y) and p-l (z) into W with external b (-p).
    colour -(i/2) C_A S_2 ; two positions (x2)."""
    mu, nu, r, rp, s, sp_ = [new_idx(x) for x in "mnrstu"]
    f1, f2, f3 = K, vsub(K, Lv), vsub(K, P)
    el = [("i", mu), ("s", f3), ("i", s), ("s", f2), ("i", r), ("s", f1)]
    fac = [fp(f1), fp(f2), fp(f3)] + [vtx()] * 3 + [
        gluon_prop(r, rp, Lv), gluon_prop(s, sp_, vsub(P, Lv)),
        three_gluon(nu, vneg(P), rp, Lv, sp_, vsub(P, Lv)), [T(pconst(Fr(-1, 2) * 2), 1)]]
    return prod(trace(el, bmhv), *fac, floop(3), ext_gluon(bmhv, mu, nu, which), wick(2))


def gluon_class_iii(bmhv, which):
    """gluon loop: bare gluon p-k, chain gluon k with fermion bubble (l, l-k). colour C_A S_2, symmetry 1."""
    mu, nu, al, alp, be, bep, y, z = [new_idx(x) for x in "mnabcdyz"]
    U = three_gluon(mu, P, al, vneg(vsub(P, K)), be, vneg(K))
    W = three_gluon(nu, vneg(P), alp, vsub(P, K), bep, K)
    el = [("i", y), ("s", vsub(Lv, K)), ("i", z), ("s", Lv)]
    fac = [fp(Lv), fp(vsub(Lv, K)), vtx(), vtx(), gluon_prop(al, alp, vsub(P, K)),
           gluon_prop(be, y, K), gluon_prop(z, bep, K), U, W]
    return prod(trace(el, bmhv), *fac, floop(2), ext_gluon(bmhv, mu, nu, which), wick(2))


def gluon_class_v(bmhv, which, coef):
    return gluon_fermion_oneloop(bmhv, which, vct=coef)


def gluon_class_vi(bmhv, which, kind, coef):
    """gluon loop with two-point counterterm on the chain gluon k (one loop in k)"""
    mu, nu, al, alp, be, bep, y, z = [new_idx(x) for x in "mnabcdyz"]
    U = three_gluon(mu, P, al, vneg(vsub(P, K)), be, vneg(K))
    W = three_gluon(nu, vneg(P), alp, vsub(P, K), bep, K)
    fac = [gluon_prop(al, alp, vsub(P, K)), gluon_prop(be, y, K), gg_ct(y, z, K, kind, coef),
           gluon_prop(z, bep, K), U, W]
    return prod(*fac, ext_gluon(bmhv, mu, nu, which), wick(1))


def gluon_class_vii(bmhv, which, coef, bar):
    """gluon loop with the three-gluon counterterm at U or at W (1/2 each)"""
    out = []
    for pos in (0, 1):
        mu, nu, al, alp, be, bep = [new_idx(x) for x in "mnabcd"]
        U = three_gluon(mu, P, al, vneg(vsub(P, K)), be, vneg(K), bar=(bar and pos == 0),
                        coef=coef if pos == 0 else 1)
        W = three_gluon(nu, vneg(P), alp, vsub(P, K), bep, K, bar=(bar and pos == 1),
                        coef=coef if pos == 1 else 1)
        out += prod(gluon_prop(al, alp, vsub(P, K)), gluon_prop(be, bep, K), U, W, scal(Fr(1, 2)),
                    ext_gluon(bmhv, mu, nu, which), wick(1))
    return out
