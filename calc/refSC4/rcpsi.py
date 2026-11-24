"""refSC4: own computation of the BMHV two-loop Rbar c psi function at c(p) psi(0), to O(eta), eta = phat^2/p^2,
pure-gauge colours (C2 CA, CA^2; C2^2 should vanish), general xi.  Nothing is imported from calc/track* or calc/ref*
other than the FORM buffer header calc/trackM4/form_hdr.txt.

Graphs written by hand (10 two-loop graphs without self-loops + 6 one-loop graphs with one one-loop counterterm).
Euclidean rules from weight e^{-S}, D = d - i g T G, (Dc)^a = dc^a + g f^{abc} G^b c^c, F = dG - dG + g f G G:
  fermion prop (-i) qbar-slash/q^2 (q along the fermion flow, towards Rbar; only qbar survives between P_R ... P_L),
  fermion vertex i gbar^mu T^a, gluon prop [delta - (1-xi) q q/q^2]/q^2, ghost prop 1/q^2,
  ghost vertex i f^{a_out a_gluon a_in} P_out^mu (P_out = momentum of the outgoing ghost, towards Rbar),
  3-gluon vertex (all incoming) i f^{a1a2a3}[d12 (q1-q2)_3 + d23 (q2-q3)_1 + d31 (q3-q1)_2],
  ghost loop -1, gluon-loop self-energy 1/2.  The Rbar vertex and the tree (both -i T) cancel in the ratio.
Function r = (1/4) tr_4[X] with X the Dirac string, ratio to the tree; units a^2 x colour; per-loop measure
e^{eps gamma} int d^dk/pi^{d/2} (Forcer MSbar), p^2 = 1, L = ln(p^2/mu^2) restored by (p^2)^{-n eps}.
Hat moments from hatcond.py (own Gaussian/Wishart block derivation).
Usage: python3 -I rcpsi.py   (BMHV only)
"""
import os, sys, re, subprocess, itertools, pickle
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hatcond

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()
SCHEME = 'BM'
BM = True


# ---------------------------------------------------------------- momenta as dicts over k1, k2, pe
def M(**kw):
    return {k: v for k, v in kw.items() if v}


def madd(a, b, sb=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + sb * v
    return {k: v for k, v in out.items() if v}


def vec(q, idx):
    return '(' + ''.join('%+d*%s(%s)' % (c, k, idx) for k, c in q.items()) + ')'


def sl(q):          # barred slash on line 1 (Bp of a full vector = its barred part)
    return '(' + ''.join('%+d*g_(1,%s)' % (c, 'kb' + k[1] if k != 'pe' else 'pbb') for k, c in q.items()) + ')'


def key(q):
    return tuple(sorted(q.items()))


class G:
    def __init__(self, name, top, kmap, lines):
        self.name, self.top, self.kmap, self.lines = name, top, kmap, lines
        self.f = []
        self.dens = []
        self.col = []
        self.w = 1

    def den(self, q):
        self.dens.append(q)
        return 'DEN(%d)' % (len(self.dens) - 1)

    def FP(self, q):
        return '(-i_)*%s*%s' % (sl(q), self.den(q))

    def FV(self, J, m):
        J, m = 'z' + J, 'z' + m
        return 'i_*g_(1,%s)*Bp(%s,%s)' % (J, J, m)

    def GL(self, q, m, n):
        m, n = 'z' + m, 'z' + n
        d1 = self.den(q)
        d2 = self.den(q)
        return '(d_(%s,%s)*%s-(1-xi)*%s*%s*%s*%s)' % (m, n, d1, vec(q, m), vec(q, n), d1, d2)

    def GV(self, n, P):
        n = 'z' + n
        return 'i_*%s' % vec(P, n)

    def V3(self, legs):
        (i1, q1), (i2, q2), (i3, q3) = [('z' + i, q) for i, q in legs]
        return 'i_*(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)' % (
            i1, i2, vec(madd(q1, q2, -1), i3), i2, i3, vec(madd(q2, q3, -1), i1), i3, i1, vec(madd(q3, q1, -1), i2))


k1, k2, P = M(k1=1), M(k2=1), M(pe=1)
mk = lambda *xs: (lambda acc: acc)(__import__('functools').reduce(lambda a, b: madd(a, b), xs, {}))
pk1 = madd(P, k1, -1)
pk2 = madd(P, k2, -1)
pk12 = madd(pk1, k2, -1)
k12 = madd(k1, k2)
k1m2 = madd(k1, k2, -1)

# topologies (line momenta in terms of the k's/pe given per graph through kmap: k -> combination of Forcer lines)
TOP = {'KITE': 'vx(Q,-p1,-p4)*vx(p4,-p2,-p5)*vx(p1,p2,-p3)*vx(p3,p5,-Q)',
       'INS': 'vx(Q,-p1,-p5)*vx(p1,-p2,-p3)*vx(p2,p3,-p4)*vx(p4,p5,-Q)',
       'ONE': 'vx(Q,-p1,-p2)*vx(p1,p2,-Q)'}
TOPLINES = {'KITE': [M(l1=1), M(l2=1), M(l1=1, l2=1), M(Q=1, l1=-1), M(Q=1, l1=-1, l2=-1)],
            'INS': [M(l1=1), M(l2=1), M(l1=1, l2=-1), M(l1=1), M(Q=1, l1=-1)],
            'ONE': [M(l1=1), M(Q=1, l1=-1)]}


def graphs():
    out = []
    # ---- one-loop graph G0 and the counterterm graphs
    def g0(name, ins=None):
        g = G(name, 'ONE', {'k1': M(p1=1)}, None)
        fp = g.FP(k1)
        if ins == 'Fk':
            fp = fp + '*cF*(-i_)*%s*' % sl(k1) + g.FP(k1)
        gl = g.GL(k1, 'm1', 'n1')
        if ins == 'Gg':
            gl = g.GL(k1, 'm1', 'r1') + '*cG*(-1)*(k1.k1*d_(zr1,zr2)-k1(zr1)*k1(zr2))*' + g.GL(k1, 'r2', 'n1')
        gh = g.GV('n1', pk1) + '*' + g.den(pk1)
        if ins == 'Ck':
            gh += '*cC*(-1)*(%s)*' % sq(pk1) + g.den(pk1)
        extra = {'Fv': 'cV', 'Cv': 'cCv', 'Rv': 'cR'}.get(ins, '1')
        g.f = [fp, g.FV('J1', 'm1'), gl, gh, extra]
        g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a', 'x1', 'I'), ('f', 'b', 'a', 'c')]
        g.loops = 1
        return g
    out.append(g0('G0'))
    for ins in ('Fk', 'Fv', 'Ck', 'Cv', 'Gg', 'Rv'):
        g = g0('CT_' + ins, ins)
        out.append(g)
    # ---- (1) planar ladder
    g = G('L1_ladder', 'KITE', {'k1': M(p1=1), 'k2': M(p2=1)}, None)
    g.f = [g.FP(k12), g.FV('J2', 'm2'), g.FP(k1), g.FV('J1', 'm1'), g.GL(k1, 'm1', 'n1'), g.GL(k2, 'm2', 'n2'),
           g.GV('n1', pk1), g.den(pk1), g.GV('n2', pk12), g.den(pk12)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a2', 'x1', 'x2'), ('T', 'a1', 'x2', 'I'), ('f', 'e', 'a1', 'c'), ('f', 'b', 'a2', 'e')]
    out.append(g)
    # ---- (2) crossed ladder
    g = G('L2_crossed', 'KITE', {'k1': M(p1=1), 'k2': M(p2=1)}, None)
    g.f = [g.FP(k12), g.FV('J2', 'm2'), g.FP(k2), g.FV('J1', 'm1'), g.GL(k1, 'm2', 'n1'), g.GL(k2, 'm1', 'n2'),
           g.GV('n1', pk1), g.den(pk1), g.GV('n2', pk12), g.den(pk12)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a1', 'x1', 'x2'), ('T', 'a2', 'x2', 'I'), ('f', 'e', 'a1', 'c'), ('f', 'b', 'a2', 'e')]
    out.append(g)
    # ---- (3) 3-gluon vertex, two legs on the fermion line
    g = G('L3_3gF', 'INS', {'k1': M(p1=1), 'k2': M(p2=1)}, None)
    g.f = [g.FP(k1), g.FV('J2', 'm2'), g.FP(k2), g.FV('J1', 'm1'), g.GL(k1, 'n1', 'r1'), g.GL(k2, 'r2', 'm1'),
           g.GL(k1m2, 'r3', 'm2'), g.V3([('r1', k1), ('r2', madd({}, k2, -1)), ('r3', madd({}, k1m2, -1))]),
           g.GV('n1', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a3', 'x1', 'x2'), ('T', 'a2', 'x2', 'I'), ('f', 'a1', 'a2', 'a3'), ('f', 'b', 'a1', 'c')]
    out.append(g)
    # ---- (4) 3-gluon vertex, two legs on the ghost line
    g = G('L4_3gC', 'KITE', {'k1': M(p1=1, p2=1), 'k2': M(p1=1)}, None)
    g.f = [g.FP(k1), g.FV('J1', 'm1'), g.GL(k1, 'r1', 'm1'), g.GL(k2, 'n1', 'r2'), g.GL(k1m2, 'n2', 'r3'),
           g.V3([('r1', madd({}, k1, -1)), ('r2', k2), ('r3', k1m2)]),
           g.GV('n1', pk2), g.den(pk2), g.GV('n2', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a1', 'x1', 'I'), ('f', 'a1', 'a2', 'a3'), ('f', 'e', 'a2', 'c'), ('f', 'b', 'a3', 'e')]
    out.append(g)
    # ---- (5) gluon self-energy, gluon loop (1/2)
    g = G('L5_gSEg', 'INS', {'k1': M(p1=1), 'k2': M(p2=1)}, None)
    g.f = [g.FP(k1), g.FV('J1', 'm1'), g.GL(k1, 'n1', 'r1'), g.GL(k2, 'r2', 's2'), g.GL(k1m2, 'r3', 's3'),
           g.GL(k1, 's1', 'm1'), g.V3([('r1', k1), ('r2', madd({}, k2, -1)), ('r3', madd({}, k1m2, -1))]),
           g.V3([('s2', k2), ('s3', k1m2), ('s1', madd({}, k1, -1))]), g.GV('n1', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a4', 'x1', 'I'), ('f', 'a1', 'a2', 'a3'), ('f', 'a2', 'a3', 'a4'), ('f', 'b', 'a1', 'c')]
    g.w = sp.Rational(1, 2)
    out.append(g)
    # ---- (6) gluon self-energy, ghost loop (-1)
    g = G('L6_gSEc', 'INS', {'k1': M(p1=1), 'k2': M(p2=1)}, None)
    g.f = [g.FP(k1), g.FV('J1', 'm1'), g.GL(k1, 'n1', 'r1'), g.GL(k1, 's1', 'm1'),
           g.GV('r1', k2), g.den(k2), g.GV('s1', madd(k2, k1, -1)), g.den(k1m2), g.GV('n1', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a4', 'x1', 'I'), ('f', 'A', 'a1', 'B'), ('f', 'B', 'a4', 'A'), ('f', 'b', 'a1', 'c')]
    g.w = -1
    out.append(g)
    # ---- (7) fermion vertex correction
    g = G('L7_Fvert', 'INS', {'k1': M(p1=1), 'k2': M(p3=-1)}, None)
    g.f = [g.FP(k1), g.FV('J3', 'm3'), g.FP(k12), g.FV('J2', 'm2'), g.FP(k2), g.FV('J1', 'm1'),
           g.GL(k2, 'm3', 'm1'), g.GL(k1, 'n1', 'm2'), g.GV('n1', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a', 'x1', 'x2'), ('T', 'a2', 'x2', 'x3'), ('T', 'a', 'x3', 'I'), ('f', 'b', 'a2', 'c')]
    out.append(g)
    # ---- (8) fermion self-energy insertion
    g = G('L8_FSE', 'INS', {'k1': M(p1=1), 'k2': M(p3=-1)}, None)
    g.f = [g.FP(k1), g.FV('J3', 'm3'), g.FP(k12), g.FV('J2', 'm2'), g.FP(k1), g.FV('J1', 'm1'),
           g.GL(k2, 'm3', 'm2'), g.GL(k1, 'n1', 'm1'), g.GV('n1', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a', 'x1', 'x2'), ('T', 'a', 'x2', 'x3'), ('T', 'a1', 'x3', 'I'), ('f', 'b', 'a1', 'c')]
    out.append(g)
    # ---- (9) ghost vertex correction
    g = G('L9_Cvert', 'KITE', {'k1': M(Q=1, p1=-1, p2=-1), 'k2': M(p1=1)}, None)
    g.f = [g.FP(k1), g.FV('J1', 'm1'), g.GL(k2, 'n1', 'n3'), g.GL(k1, 'n2', 'm1'),
           g.GV('n1', pk2), g.den(pk2), g.GV('n2', pk12), g.den(pk12), g.GV('n3', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a1', 'x1', 'I'), ('f', 'e1', 'a', 'c'), ('f', 'e2', 'a1', 'e1'), ('f', 'b', 'a', 'e2')]
    out.append(g)
    # ---- (10) ghost self-energy insertion
    g = G('L10_CSE', 'INS', {'k1': M(Q=1, p1=-1), 'k2': M(p2=1)}, None)
    g.f = [g.FP(k1), g.FV('J1', 'm1'), g.GL(k1, 'n1', 'm1'), g.GL(k2, 'n2', 'n3'),
           g.GV('n1', pk1), g.den(pk1), g.GV('n2', pk12), g.den(pk12), g.GV('n3', pk1), g.den(pk1)]
    g.col = [('T', 'b', 'Rb', 'x1'), ('T', 'a1', 'x1', 'I'), ('f', 'e1', 'a1', 'c'), ('f', 'e2', 'a', 'e1'), ('f', 'b', 'a', 'e2')]
    out.append(g)
    for g in out:
        if not hasattr(g, 'loops'):
            g.loops = 2
    return out


def sq(q):
    terms = []
    ks = list(q.items())
    for (a, ca), (b, cb) in itertools.product(ks, ks):
        terms.append('%+d*%s.%s' % (ca * cb, a, b))
    return ''.join(terms)


# ---------------------------------------------------------------- colour (explicit SU(N))
def sun(N):
    Ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; Ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; Ts.append(m)
    for l in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(l):
            m[i, i] = 1
        m[l, l] = -l
        Ts.append(m / np.sqrt(2 * l * (l + 1)))
    T = np.array(Ts)
    f = -2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T))
    return T, f.real


def colour(g, N):
    T, f = sun(N)
    ops, subs, L = [], [], {}
    lt = lambda x: L.setdefault(x, 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'[len(L)])
    for t in g.col:
        if t[0] == 'T':
            ops.append(T); subs.append(lt(t[1]) + lt(t[2]) + lt(t[3]))
        else:
            ops.append(f); subs.append(lt(t[1]) + lt(t[2]) + lt(t[3]))
    out = lt('c') + lt('Rb') + lt('I')
    Mx = np.einsum(','.join(subs) + '->' + out, *ops)
    # project on the tree T^c_{Rb I}
    return np.einsum('cri,cir->', Mx, T) / (np.einsum('cri,cir->', T, T))


def fit_colour(vals, basis):
    """vals: {N: complex}; basis: list of (i,j) for C2^i CA^j; exact rational fit, overdetermined."""
    Ns = sorted(vals)
    A = sp.Matrix([[sp.Rational(N * N - 1, 2 * N) ** i * sp.Integer(N) ** j for (i, j) in basis] for N in Ns])
    out = []
    for part in (0, 1):
        y = sp.Matrix([sp.nsimplify(round((vals[N].real if part == 0 else vals[N].imag), 10), rational=True) for N in Ns])
        sol = (A.T * A).LUsolve(A.T * y)
        res = A * sol - y
        assert all(abs(float(x)) < 1e-8 for x in res), ('colour fit residual', res.T)
        out.append(sol)
    return {b: out[0][i] + sp.I * out[1][i] for i, b in enumerate(basis)}


# ---------------------------------------------------------------- FORM program
def lines_of(g):
    """assign every DEN to a Forcer line; returns FORM replacement for DEN(i)"""
    TL = TOPLINES[g.top]
    # express k1, k2, pe in l-basis via kmap (p_i of the topology are l-combos)
    pl = {('p%d' % (i + 1)): TL[i] for i in range(len(TL))}

    def to_l(q):          # q over k1,k2,pe -> over l1,l2,Q
        out = {}
        for k, c in q.items():
            if k == 'pe':
                out = madd(out, {'Q': c})
            else:
                for pn, cp in g.kmap[k].items():
                    base = {'Q': 1} if pn == 'Q' else pl[pn]
                    out = madd(out, {kk: vv * cp for kk, vv in base.items()}) if True else None
                    # scale by c
                if c != 1:
                    raise ValueError
        return out

    def to_l_full(q):
        out = {}
        for k, c in q.items():
            if k == 'pe':
                out = madd(out, {'Q': c})
            else:
                for pn, cp in g.kmap[k].items():
                    base = {'Q': 1} if pn == 'Q' else pl[pn]
                    out = madd(out, {kk: vv * cp * c for kk, vv in base.items()})
        return out
    assign = []
    used = {}
    for q in g.dens:
        ql = to_l_full(q)
        cands = [i for i, L in enumerate(TL) if key(L) == key(ql) or key(L) == key({k: -v for k, v in ql.items()})]
        assert cands, (g.name, q, ql)
        assign.append(cands)
    return assign, to_l_full


def program(g, tag):
    assign, to_l = lines_of(g)
    TL = TOPLINES[g.top]
    # line powers: count, for INS give at least one power to p4 when the class l1 has >= 2 dens
    cnt = {}
    for c in assign:
        cnt.setdefault(tuple(c), 0)
        cnt[tuple(c)] += 1
    rep = {}
    for i, c in enumerate(assign):
        rep[i] = c
    num = '*'.join('(%s)' % x for x in g.f)
    # DEN(i) -> symbol of its class
    cls = {}
    for i, c in enumerate(assign):
        cls[i] = 'dl' + 'x'.join(str(x + 1) for x in c)
    for i in range(len(assign)):
        num = num.replace('DEN(%d)' % i, cls[i])
    classes = sorted(set(cls.values()))
    # k -> Forcer momenta (for the dot products after hat averaging)
    kf = {}
    for k in ('k1', 'k2'):
        if k in g.kmap:
            kf[k] = g.kmap[k]
    def dotf(a, b):     # F_ab in terms of p_i.p_j, Q
        A = kf[a] if a != 'pe' else {'Q': 1}
        B = kf[b] if b != 'pe' else {'Q': 1}
        terms = []
        for (x, cx), (y, cy) in itertools.product(A.items(), B.items()):
            terms.append('(%d)*%s.%s' % (cx * cy, x, y))
        return '+'.join(terms)
    L = [HDR.rstrip(), '#include- forcer.h',
         'S nn1,nn2,nn3,nn4,nn5,xi,et,Dd,cF,cV,cC,cCv,cG,cR,F11,F12,F22,F1p,F2p,H11,H12,H22,H1p,H2p,X11,X12,X22,V1,V2,G11,G12,G22;',
         'S ' + ','.join(classes) + ';',
         'CF Bp,HT;', 'V k1,k2,pe,kb1,kb2,pbb;', 'Dimension Dd;',
         'I zm1,zm2,zm3,zn1,zn2,zn3,zr1,zr2,zr3,zs1,zs2,zs3;', 'I zJ1=4,zJ2=4,zJ3=4,zW1=4,zW2=4;',
         'L E = %s;' % num, '.sort']
    L.append('id d_(zm1?,zm1?) = Dd;')
    L.append('repeat;')
    L.append(' id Bp(zW1?,zm1?)*Bp(zW2?,zm1?) = d_(zW1,zW2);')
    L.append('endrepeat;')
    if BM:
        L.append('id Bp(zW1?,k1) = kb1(zW1);\nid Bp(zW1?,k2) = kb2(zW1);\nid Bp(zW1?,pe) = pbb(zW1);')
    else:
        L.append('id Bp(J1?,k1) = k1(J1);\nid Bp(J1?,k2) = k2(J1);\nid Bp(J1?,pe) = pe(J1);')
    L.append('.sort')
    L.append('#$bad = 0;\nif (count(Bp,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER-BP\n#terminate\n#endif')
    if not BM:
        # NDR: slashes also full d-dim -> use kb as full vectors
        L.append('id g_(1,kb1) = g_(1,k1);\nid g_(1,kb2) = g_(1,k2);\nid g_(1,pbb) = g_(1,pe);')
    L.append('trace4,1;\n.sort')
    if BM:
        L.append('id kb1.kb1 = F11-H11; id kb1.kb2 = F12-H12; id kb2.kb2 = F22-H22; id kb1.pbb = F1p-H1p; '
                 'id kb2.pbb = F2p-H2p; id pbb.pbb = 1-et;')
    L.append('id k1.k1 = F11; id k1.k2 = F12; id k2.k2 = F22; id k1.pe = F1p; id k2.pe = F2p; id pe.pe = 1;')
    L.append('Multiply 1/4;\nid Dd = 4-2*ep;\n.sort')
    if BM:
        L.append('id H11 = et*F1p^2 + 2*F1p*V1 + X11;\nid H12 = et*F1p*F2p + F1p*V2 + F2p*V1 + X12;\n'
                 'id H22 = et*F2p^2 + 2*F2p*V2 + X22;\nid H1p = et*F1p + V1;\nid H2p = et*F2p + V2;\n'
                 'id et^2 = 0;\n.sort')
        L.append('if (count(V1,1,V2,1) > 2) discard;\nMultiply X11*X12*X22*V1*V2;\n'
                 'id X11^nn1?*X12^nn2?*X22^nn3?*V1^nn4?*V2^nn5? = HT(nn1-1,nn2-1,nn3-1,nn4-1,nn5-1);\n.sort')
    return L, classes, assign, dotf


def run(g):
    L, classes, assign, dotf = program(g, g.name)
    os.makedirs(FW, exist_ok=True)
    base = os.path.join(FW, '%s_%s' % (g.name, SCHEME))
    if BM:
        # pass 1: list the HT monomials
        p1 = L + ['B HT;', '.sort', 'Collect TAGF;', 'id TAGF(?a) = 1;', '.sort', 'Print +s;', '.end']
        p1 = [x.replace('CF Bp,HT;', 'CF Bp,HT,TAGF;') for x in p1]
        open(base + '_p1.frm', 'w').write('\n'.join(p1) + '\n')
        r = subprocess.run([FORM, '-q', '-p', FORCER, os.path.basename(base) + '_p1.frm'], cwd=FW, capture_output=True, text=True)
        mons = sorted(set(tuple(int(x) for x in m) for m in re.findall(r'HT\((\d+),(\d+),(\d+),(\d+),(\d+)\)', re.sub(r'\s+', '', r.stdout))))
        if r.returncode != 0:
            sys.stderr.write(r.stdout[-3000:]); raise RuntimeError('pass1 ' + g.name)
        tab = []
        for mm in mons:
            T = hatcond.table(*mm)
            expr = sp.Integer(0) + sum(cv * sp.Symbol('G11') ** k[0] * sp.Symbol('G12') ** k[1] * sp.Symbol('G22') ** k[2] for k, cv in T.items())
            expr = sp.expand(sp.series(expr.subs(hatcond.d, 4 - 2 * sp.Symbol('ep')), sp.Symbol('ep'), 0, 5).removeO())
            expr = sp.expand(expr).subs(hatcond.eta, sp.Symbol('et'))
            expr = sp.expand(expr)
            # truncate et^2
            expr = sum(expr.coeff(sp.Symbol('et'), j) * sp.Symbol('et') ** j for j in (0, 1))
            tab.append('id HT(%d,%d,%d,%d,%d) = %s;' % (mm + (str(sp.expand(expr)).replace('**', '^'),)))
        L.append('\n'.join(tab) if tab else '')
        L.append('id et^2 = 0;')
        L.append('id G11 = F11 - F1p^2;\nid G12 = F12 - F1p*F2p;\nid G22 = F22 - F2p^2;\n.sort')
    # F's -> Forcer dot products
    mp = ['id F11 = %s;' % dotf('k1', 'k1'), 'id F1p = %s;' % dotf('k1', 'pe')]
    if 'k2' in g.kmap:
        mp += ['id F12 = %s;' % dotf('k1', 'k2'), 'id F22 = %s;' % dotf('k2', 'k2'), 'id F2p = %s;' % dotf('k2', 'pe')]
    L.append('\n'.join(mp))
    # denominators
    for c in classes:
        lines = [int(x) for x in c[2:].split('x')]
        if len(lines) == 1:
            L.append('id %s^nn1? = p%d.p%d^-nn1;' % (c, lines[0], lines[0]))
        else:
            a, b = lines
            L.append('id %s^nn1? = p%d.p%d^-(nn1-1)*p%d.p%d^-1;' % (c, a, a, b, b))
    L.append('Multiply %s;' % TOP[g.top])
    L.append('.sort')
    L.append('#$bad = 0;\nif (match(HT(?a))||count(k1,1,k2,1,pe,1,kb1,1,kb2,1,pbb,1,X11,1,X12,1,X22,1,V1,1,V2,1,'
             'H11,1,H12,1,H22,1,H1p,1,H2p,1,G11,1,G12,1,G22,1,F11,1,F12,1,F22,1,F1p,1,F2p,1)) $bad = 1;\n.sort\n'
             '#if `$bad\' != 0\n#message LEFTOVER\n#terminate\n#endif')
    L.append('Dimension 4;')
    L.append('#call Forcer(msbarexpand=4,keepzeta2)\nB ep;\n.sort\nFormat nospaces;\nFormat 250;')
    L.append('#write <%s.res> "E=%%E;", E' % os.path.basename(base))
    L.append('.end')
    open(base + '.frm', 'w').write('\n'.join(L) + '\n')
    if os.path.exists(base + '.res'):
        os.remove(base + '.res')
    r = subprocess.run([FORM, '-q', '-p', FORCER, os.path.basename(base) + '.frm'], cwd=FW, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(base + '.res'):
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-1000:]); raise RuntimeError('FORM ' + g.name)
    txt = open(base + '.res').read().replace('\n', '').replace(' ', '')
    ex = txt.split('=', 1)[1].rstrip(';')
    loc = {x: sp.Symbol(x) for x in ('ep', 'xi', 'z2', 'z3', 'z4', 'z5', 'et', 'cF', 'cV', 'cC', 'cCv', 'cG', 'cR')}
    return sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=loc)


if __name__ == '__main__':
    ep, xi, et, Ls = sp.symbols('ep xi et L')
    C2, CA = sp.symbols('C2 CA')
    res = {}
    total = {0: 0, 1: 0}
    cts = {'cF': C2 * (-xi / ep + (sp.Rational(5, 6) + xi / 6 if BM else 0)),
           'cV': (-xi * C2 - (3 + xi) / 4 * CA) / ep,
           'cC': (3 - xi) / 4 * CA / ep, 'cCv': -xi / 2 * CA / ep,
           'cG': (sp.Rational(13, 6) - xi / 2) * CA / ep,
           'cR': -xi / 2 * CA / ep - (xi / 4 * CA if BM else 0)}
    one_loop = None
    for g in graphs():
        val = run(g)
        cv = {N: colour(g, N) for N in (2, 3, 4, 5)}
        Lc = 1 if (g.name == 'G0' or g.name.startswith('CT_')) else 2
        cfit = fit_colour(cv, [(i, Lc - i) for i in range(Lc + 1)])
        colexpr = sum(c * C2 ** b[0] * CA ** b[1] for b, c in cfit.items())
        val = sp.expand(val * g.w * colexpr)
        val = sp.expand(val.subs(cts))
        val = sp.expand(val * sp.exp(-g.loops * ep * Ls).series(ep, 0, 5).removeO())
        res[g.name] = val
        if g.name == 'G0':
            one_loop = val
            print('one loop:', 'eta^0 =', sp.factor(sp.series(val.coeff(et, 0), ep, 0, 2).removeO()),
                  '| eta^1 =', sp.collect(sp.expand(sp.series(val.coeff(et, 1), ep, 0, 2).removeO()), ep))
            continue
        for j in (0, 1):
            pj = sp.expand(sp.series(val.coeff(et, j), ep, 0, 1).removeO())
            total[j] += pj
        print('%-12s colour %s  N-scan %s' % (g.name, colexpr, {N: complex(round(v.real, 10), round(v.imag, 10)) for N, v in cv.items()}))
        sys.stdout.flush()
    out = {}
    for j in (0, 1):
        tj = sp.expand(total[j])
        out[j] = tj
        for cc in (C2 ** 2, C2 * CA, CA ** 2):
            part = sp.expand(tj).coeff(C2, sp.degree(cc, C2)).coeff(CA, sp.degree(cc, CA))
            part = sp.expand(part)
            print('eta^%d  %s:  poles %s ;  finite %s' % (j, cc, sp.factor(part - part.coeff(ep, 0)),
                                                        sp.collect(sp.factor(part.coeff(ep, 0)), Ls)))
    pickle.dump({'graphs': res, 'total': out}, open(os.path.join(HERE, 'res_rcpsi_%s.pkl' % SCHEME), 'wb'))
