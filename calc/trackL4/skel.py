"""Track L4: skeleton diagrams (momentum routing in the two-loop propagator family k, k+p, l, l+p, k-l).
Fermion lines are listed from the psibar end (left) to the psi end (right); fermion momenta are those flowing along
the fermion arrow (right to left).  Gluon dict: momentum q flows into end e1.  Every constant is computed by
base_fac from the Feynman rules listed in feyn.py."""
from feyn import Dg, new_idx, new_lab, I, sp, Kv, Lv, Pv, KP, LP, vec, vneg
from algebra import vadd

KmL = vec(K=1, L=-1)
LmK = vec(K=-1, L=1)
mL = vneg(Lv)
mK = vneg(Kv)
mLP = vneg(LP)


def base_fac(nP, nV, ngl, ngh, ngv, loops, sym=1, ghost_loops=0):
    return ((-I) ** nP * I ** nV * I ** ngl * (-I) ** ngh * (-1) ** ngv * I ** loops * sp.Rational(sym)
            * (-1) ** ghost_loops)


def V(i, l):
    return ('V', i, l)


def Pp(q):
    return ('P', q)


def G(e1, e2, q, l1, l2):
    return dict(e1=e1, e2=e2, q=q, l1=l1, l2=l2)


def finish(d, sym=1, ghost_loops=0, tree=1):
    nP = sum(1 for it in d.items if it[0] == 'P')
    nV = sum(1 for it in d.items if it[0] == 'V')
    d.fac = base_fac(nP, nV, len(d.gl), len(d.gh), len(d.gv), d.loops, sym, ghost_loops) / tree
    return d


# ===================================================================== fermion self-energy (tree i pslash -> /i)
def se1():
    d = Dg('SE1', 1)
    v1, v2 = new_idx(), new_idx()
    l1, l2 = new_lab(), new_lab()
    d.items = [V(v1, l1), Pp(KP), V(v2, l2)]
    d.gl = [G(v2, v1, Kv, l2, l1)]
    d.dens = [KP, Kv]
    return finish(d, tree=I)


def se_rainbow():
    d = Dg('SE-R', 2)
    v = [new_idx() for _ in range(4)]
    l = [new_lab() for _ in range(4)]
    d.items = [V(v[0], l[0]), Pp(KP), V(v[1], l[1]), Pp(LP), V(v[2], l[2]), Pp(KP), V(v[3], l[3])]
    d.gl = [G(v[3], v[0], Kv, l[3], l[0]), G(v[1], v[2], KmL, l[1], l[2])]
    d.dens = [KP, LP, KP, Kv, KmL]
    return finish(d, tree=I)


def se_crossed():
    d = Dg('SE-C', 2)
    v = [new_idx() for _ in range(4)]
    l = [new_lab() for _ in range(4)]
    d.items = [V(v[0], l[0]), Pp(mL), V(v[1], l[1]), Pp(KmL), V(v[2], l[2]), Pp(KP), V(v[3], l[3])]
    d.gl = [G(v[3], v[1], Kv, l[3], l[1]), G(v[0], v[2], LP, l[0], l[2])]
    d.dens = [Lv, KmL, KP, Kv, LP]
    return finish(d, tree=I)


def se_gluonloop():
    d = Dg('SE-VPg', 2)
    v1, v2, a1, c1, b1, a2, c2, b2 = [new_idx() for _ in range(8)]
    lv1, lv2, la1, lc1, lb1, la2, lc2, lb2 = [new_lab() for _ in range(8)]
    d.items = [V(v1, lv1), Pp(KP), V(v2, lv2)]
    d.v3 = [dict(legs=[(a1, Kv, la1), (c1, mL, lc1), (b1, LmK, lb1)], t='D'),
            dict(legs=[(a2, mK, la2), (c2, Lv, lc2), (b2, KmL, lb2)], t='D')]
    d.gl = [G(a1, v1, Kv, la1, lv1), G(c2, c1, Lv, lc2, lc1), G(b2, b1, KmL, lb2, lb1), G(v2, a2, Kv, lv2, la2)]
    d.dens = [KP, Kv, Kv, Lv, KmL]
    return finish(d, sym=sp.Rational(1, 2), tree=I)


def se_ghostloop():
    d = Dg('SE-VPgh', 2)
    v1, v2, y1, y2 = [new_idx() for _ in range(4)]
    lv1, lv2, ly1, ly2, o1, i1, o2, i2 = [new_lab() for _ in range(8)]
    d.items = [V(v1, lv1), Pp(KP), V(v2, lv2)]
    d.gl = [G(y1, v1, Kv, ly1, lv1), G(v2, y2, Kv, lv2, ly2)]
    d.gv = [dict(i=y1, pout=Lv, lo=o1, lg=ly1, li=i1), dict(i=y2, pout=LmK, lo=o2, lg=ly2, li=i2)]
    d.gh = [dict(q=Lv, lf=o1, lt=i2), dict(q=LmK, lf=o2, lt=i1)]
    d.dens = [KP, Kv, Kv, Lv, LmK]
    return finish(d, ghost_loops=1, tree=I)


def se_threegluon():
    d = Dg('SE-T3', 2)
    v1, v2, v3, ia, ib, ic = [new_idx() for _ in range(6)]
    l1, l2, l3, la, lb, lc = [new_lab() for _ in range(6)]
    d.items = [V(v1, l1), Pp(mL), V(v2, l2), Pp(mK), V(v3, l3)]
    d.v3 = [dict(legs=[(ia, KP, la), (ib, LmK, lb), (ic, mLP, lc)], t='D')]
    d.gl = [G(ia, v3, KP, la, l3), G(ib, v2, LmK, lb, l2), G(v1, ic, LP, l1, lc)]
    d.dens = [Lv, Kv, KP, LmK, LP]
    return finish(d, tree=I)


SE2 = [se_rainbow, se_crossed, se_gluonloop, se_ghostloop, se_threegluon]


# ===================================================================== Rbar(-p) c^b(0) psi(p)   (tree factor 1)
def rc1():
    """one loop: ghost Y -> Rbar carries -k (p_out = -k); gluon Y -> f1 carries k; fermion k+p"""
    d = Dg('RC1', 1)
    f1, y = new_idx(), new_idx()
    lr, lf, ly = new_lab(), new_lab(), new_lab()
    d.items = [('R', lr), Pp(KP), V(f1, lf)]
    d.gl = [G(f1, y, Kv, lf, ly)]
    d.gv = [dict(i=y, pout=mK, lo='gR', lg=ly, li='b')]
    d.gh = [dict(q=mK, lf='gR', lt=lr)]
    d.dens = [KP, Kv, Kv]
    return finish(d)


def rc_a2():
    """fermion self-energy on the internal fermion line"""
    d = Dg('RC-a2', 2)
    f1, f2, f3, y = [new_idx() for _ in range(4)]
    lr, l1, l2, l3, ly, go = [new_lab() for _ in range(6)]
    d.items = [('R', lr), Pp(KP), V(f1, l1), Pp(LP), V(f2, l2), Pp(KP), V(f3, l3)]
    d.gl = [G(f3, y, Kv, l3, ly), G(f1, f2, KmL, l1, l2)]
    d.gv = [dict(i=y, pout=mK, lo=go, lg=ly, li='b')]
    d.gh = [dict(q=mK, lf=go, lt=lr)]
    d.dens = [KP, LP, KP, Kv, KmL, Kv]
    return finish(d)


def rc_a3():
    """abelian-type vertex correction around the fermion vertex of the ghost gluon"""
    d = Dg('RC-a3', 2)
    f1, f2, f3, y = [new_idx() for _ in range(4)]
    lr, l1, l2, l3, ly, go = [new_lab() for _ in range(6)]
    d.items = [('R', lr), Pp(mL), V(f1, l1), Pp(KmL), V(f2, l2), Pp(KP), V(f3, l3)]
    d.gl = [G(f3, f1, Kv, l3, l1), G(y, f2, LP, ly, l2)]
    d.gv = [dict(i=y, pout=LP, lo=go, lg=ly, li='b')]
    d.gh = [dict(q=LP, lf=go, lt=lr)]
    d.dens = [Lv, KmL, KP, Kv, LP, LP]
    return finish(d)


def rc_b():
    """non-abelian: ghost gluon into a three-gluon vertex X joined to f1, f2"""
    d = Dg('RC-b', 2)
    f1, f2, y, xa, xb, xc = [new_idx() for _ in range(6)]
    lr, l1, l2, ly, la, lb, lc, go = [new_lab() for _ in range(8)]
    d.items = [('R', lr), Pp(LP), V(f1, l1), Pp(KP), V(f2, l2)]
    # X legs (incoming): from f1: k-l ; to f2: -k ; to Y: +l
    d.v3 = [dict(legs=[(xa, KmL, la), (xb, mK, lb), (xc, Lv, lc)], t='D')]
    d.gl = [G(xa, f1, KmL, la, l1), G(f2, xb, Kv, l2, lb), G(xc, y, Lv, lc, ly)]
    d.gv = [dict(i=y, pout=mL, lo=go, lg=ly, li='b')]
    d.gh = [dict(q=mL, lf=go, lt=lr)]
    d.dens = [LP, KP, KmL, Kv, Lv, Lv]
    return finish(d)


def rc_c_gluon():
    """gluon-loop self-energy on the gluon line of RC1"""
    d = Dg('RC-cg', 2)
    f1, y, a1, c1, b1, a2, c2, b2 = [new_idx() for _ in range(8)]
    lr, lf, ly, la1, lc1, lb1, la2, lc2, lb2, go = [new_lab() for _ in range(10)]
    d.items = [('R', lr), Pp(KP), V(f1, lf)]
    d.v3 = [dict(legs=[(a1, Kv, la1), (c1, mL, lc1), (b1, LmK, lb1)], t='D'),
            dict(legs=[(a2, mK, la2), (c2, Lv, lc2), (b2, KmL, lb2)], t='D')]
    d.gl = [G(a1, y, Kv, la1, ly), G(c2, c1, Lv, lc2, lc1), G(b2, b1, KmL, lb2, lb1), G(f1, a2, Kv, lf, la2)]
    d.gv = [dict(i=y, pout=mK, lo=go, lg=ly, li='b')]
    d.gh = [dict(q=mK, lf=go, lt=lr)]
    d.dens = [KP, Kv, Kv, Kv, Lv, KmL]
    return finish(d, sym=sp.Rational(1, 2))


def rc_c_ghost():
    """ghost-loop self-energy on the gluon line of RC1"""
    d = Dg('RC-cgh', 2)
    f1, y, y1, y2 = [new_idx() for _ in range(4)]
    lr, lf, ly, ly1, ly2, o1, i1, o2, i2, go = [new_lab() for _ in range(10)]
    d.items = [('R', lr), Pp(KP), V(f1, lf)]
    d.gl = [G(y1, y, Kv, ly1, ly), G(f1, y2, Kv, lf, ly2)]
    d.gv = [dict(i=y, pout=mK, lo=go, lg=ly, li='b'),
            dict(i=y1, pout=Lv, lo=o1, lg=ly1, li=i1), dict(i=y2, pout=LmK, lo=o2, lg=ly2, li=i2)]
    d.gh = [dict(q=mK, lf=go, lt=lr), dict(q=Lv, lf=o1, lt=i2), dict(q=LmK, lf=o2, lt=i1)]
    d.dens = [KP, Kv, Kv, Kv, Lv, LmK]
    return finish(d, ghost_loops=1)


def rc_d_ladder():
    """two ghost-line gluons: g1-f1, Yc-f2"""
    d = Dg('RC-dl', 2)
    f1, f2, g1, yc = [new_idx() for _ in range(4)]
    lr, l1, l2, lg1, lyc, s, go = [new_lab() for _ in range(7)]
    d.items = [('R', lr), Pp(LP), V(f1, l1), Pp(KP), V(f2, l2)]
    d.gl = [G(g1, f1, KmL, lg1, l1), G(f2, yc, Kv, l2, lyc)]
    d.gv = [dict(i=g1, pout=mL, lo=go, lg=lg1, li=s + 'i'), dict(i=yc, pout=mK, lo=s + 'o', lg=lyc, li='b')]
    d.gh = [dict(q=mL, lf=go, lt=lr), dict(q=mK, lf=s + 'o', lt=s + 'i')]
    d.dens = [LP, KP, KmL, Kv, Lv, Kv]
    return finish(d)


def rc_d_crossed():
    """two ghost-line gluons: g1-f2, Yc-f1"""
    d = Dg('RC-dc', 2)
    f1, f2, g1, yc = [new_idx() for _ in range(4)]
    lr, l1, l2, lg1, lyc, s, go = [new_lab() for _ in range(7)]
    d.items = [('R', lr), Pp(LP), V(f1, l1), Pp(KP), V(f2, l2)]
    d.gl = [G(yc, f1, KmL, lyc, l1), G(f2, g1, Kv, l2, lg1)]
    d.gv = [dict(i=g1, pout=mL, lo=go, lg=lg1, li=s + 'i'), dict(i=yc, pout=KmL, lo=s + 'o', lg=lyc, li='b')]
    d.gh = [dict(q=mL, lf=go, lt=lr), dict(q=KmL, lf=s + 'o', lt=s + 'i')]
    d.dens = [LP, KP, KmL, KmL, Kv, Lv]
    return finish(d)


def rc_e():
    """two ghost-line gluons into a three-gluon vertex X joined to f1"""
    d = Dg('RC-e', 2)
    f1, g1, yc, xa, xb, xc = [new_idx() for _ in range(6)]
    lr, l1, lg1, lyc, la, lb, lc, s, go = [new_lab() for _ in range(9)]
    d.items = [('R', lr), Pp(KP), V(f1, l1)]
    d.v3 = [dict(legs=[(xa, Lv, la), (xb, KmL, lb), (xc, mK, lc)], t='D')]
    d.gl = [G(xa, g1, Lv, la, lg1), G(xb, yc, KmL, lb, lyc), G(f1, xc, Kv, l1, lc)]
    d.gv = [dict(i=g1, pout=mK, lo=go, lg=lg1, li=s + 'i'), dict(i=yc, pout=LmK, lo=s + 'o', lg=lyc, li='b')]
    d.gh = [dict(q=mK, lf=go, lt=lr), dict(q=LmK, lf=s + 'o', lt=s + 'i')]
    d.dens = [KP, Lv, KmL, Kv, Kv, LmK]
    return finish(d)


def rc_g1():
    """ghost self-energy on the internal ghost line"""
    d = Dg('RC-g1', 2)
    f1, g1, g2, yc = [new_idx() for _ in range(4)]
    lr, l1, lg, lyc, s1, s2, go = [new_lab() for _ in range(7)]
    d.items = [('R', lr), Pp(KP), V(f1, l1)]
    d.gl = [G(g1, g2, LmK, lg + '1', lg + '2'), G(f1, yc, Kv, l1, lyc)]
    d.gv = [dict(i=g1, pout=mK, lo=go, lg=lg + '1', li=s1 + 'i'), dict(i=g2, pout=mL, lo=s1 + 'o', lg=lg + '2', li=s2 + 'i'),
            dict(i=yc, pout=mK, lo=s2 + 'o', lg=lyc, li='b')]
    d.gh = [dict(q=mK, lf=go, lt=lr), dict(q=mL, lf=s1 + 'o', lt=s1 + 'i'), dict(q=mK, lf=s2 + 'o', lt=s2 + 'i')]
    d.dens = [KP, Kv, Kv, Kv, Lv, KmL]
    return finish(d)


def rc_g2():
    """ghost-vertex correction: gluon g1-Yc, g2-f1"""
    d = Dg('RC-g2', 2)
    f1, g1, g2, yc = [new_idx() for _ in range(4)]
    lr, l1, lg, lg2, s1, s2, go = [new_lab() for _ in range(7)]
    d.items = [('R', lr), Pp(KP), V(f1, l1)]
    d.gl = [G(yc, g1, KmL, lg + 'y', lg + '1'), G(f1, g2, Kv, l1, lg2)]
    d.gv = [dict(i=g1, pout=mK, lo=go, lg=lg + '1', li=s1 + 'i'), dict(i=g2, pout=mL, lo=s1 + 'o', lg=lg2, li=s2 + 'i'),
            dict(i=yc, pout=KmL, lo=s2 + 'o', lg=lg + 'y', li='b')]
    d.gh = [dict(q=mK, lf=go, lt=lr), dict(q=mL, lf=s1 + 'o', lt=s1 + 'i'), dict(q=KmL, lf=s2 + 'o', lt=s2 + 'i')]
    d.dens = [KP, Kv, Kv, Lv, KmL, KmL]
    return finish(d)


RC2 = [rc_a2, rc_a3, rc_b, rc_c_gluon, rc_c_ghost, rc_d_ladder, rc_d_crossed, rc_e, rc_g1, rc_g2]
