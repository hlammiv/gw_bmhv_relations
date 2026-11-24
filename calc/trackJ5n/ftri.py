"""Track J5n class F: the three-loop gluon two-point graph with two closed fermion triangles (loop A carries the
external gluon eg(p), loop B eg2(-p); A1-B1 and A2-B2 joined by gluons), BMHV or NDR, general xi, phat = 0.
Same Minkowski Feynman rules and Euclidean conversion as gen.py (calc/trackL8): fermion vertex i gbar^mu (BMHV) /
i gamma^mu (NDR), propagator i qslash/q^2 (barred in BMHV), gluon -i[g-(1-xi)kk/k^2]/k^2, each closed fermion loop
(-1) x (1/2) (gamma5-odd half dropped: each triangle then gives exactly its f^{abc} part, the d^{abc} part vanishes for
an anomaly-free representation), i per loop.  Graph weight: the four orientation pairs (oA, oB) with weight 1/2
(the two isomorphism classes {++,--}, {+-,-+} have no automorphism).  Colour: exact SU(N) value / S2^2, fitted to
c1 C2 + c2 CA over N = 2..5.
BMHV bar algebra with three loop momenta: kb_i.kb_j = -(F_ij - h_ij), kb_i.pb = -F_ip, pb.pb = -1 (p^2 = -1),
h_ij = hat Gram, conditional moments E[prod h | G], G_ij = F_ij - F_ip F_jp, from calc/refJ5/hatmom.py (imported:
O(N)-invariant matching weights, N = 3-2ep, rank -2ep).
Usage: python3 -I ftri.py B|N   -> res3_GG<s>_F.pkl in the same format as j5n.py."""
import os, sys, re, pickle, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
import gen
HERE = gen.HERE
sys.path.insert(0, os.path.join(HERE, '..', 'refJ5'))
ep, xi, Ls, C2, CA, S2 = sp.symbols('ep xi L C2 CA S2')

# momenta: l = KK1 (loop A), k = KK2 (gluon), r = KK3 (loop B), external p
MOM = {'l': {'KK1': 1}, 'k': {'KK2': 1}, 'r': {'KK3': 1}}


def lin(**kw):
    return {k: v for k, v in kw.items() if v}


def mstr(v, kind, idx=None, line=None, bm=True):
    names = {'KK1': ('KK1', 'kb1'), 'KK2': ('KK2', 'kb2'), 'KK3': ('KK3', 'kb3'), 'p': ('p', 'pb')}
    terms = []
    for k, c in sorted(v.items()):
        nm = names[k][1 if (bm and kind == 'slash') else 0]
        if kind == 'slash':
            terms.append('(%d)*g_(%d,%s)' % (c, line, nm))
        else:
            terms.append('(%d)*%s(%s)' % (c, nm, idx))
    return '(' + '+'.join(terms) + ')'


def loop(line, nodes, bm, cnt):
    """nodes: list of (gluon index, incoming fermion momentum (dict), den name) in Dirac order"""
    f = []
    for gi, q, dn in nodes:
        if bm:
            cnt[0] += 1
            m = 'lm%d' % cnt[0]
            f.append('i_*g_(%d,%s)*PBAR(%s,%s)' % (line, m, m, gi))
        else:
            f.append('i_*g_(%d,%s)' % (line, gi))
        f.append('i_*%s*%s' % (mstr(q, 'slash', line=line, bm=bm), dn))
    f.append('(-1/2)')
    return '*'.join(f)


def graph(oA, oB, bm):
    """returns (FORM string without projector, colour chains)"""
    cnt = [0]
    l, k, r = {'KK1': 1}, {'KK2': 1}, {'KK3': 1}
    p = {'p': 1}
    add = lambda *vs: {key: sum(v.get(key, 0) for v in vs) for key in set().union(*vs)}
    neg = lambda v: {a: -b for a, b in v.items()}
    clean = lambda v: {a: b for a, b in v.items() if b}
    km = clean(add(p, neg(k)))           # p - k on gluon line 2 (A2 -> B2)
    # Forcer lines: P1 l, P2 A-mid, P3 l - p, P4 k, P5 p - k, P6 r, P7 B-mid, P8 r + p
    if oA > 0:     # flow A0 -> A1 -> A2 -> A0: q(A0A1) = l, q(A1A2) = l - k, q(A2A0) = l - p
        qa = {'01': l, 'mid': clean(add(l, neg(k))), '20': clean(add(l, neg(p)))}
        # Dirac order A0, A2, A1: V(A0) S(q_A2A0) V(A2) S(q_A1A2) V(A1) S(q_A0A1)
        A = [('muext', qa['20'], 'den3'), ('ia2', qa['mid'], 'den2'), ('ia1', qa['01'], 'den1')]
        chA = ('X', 'E2', 'E1')
    else:          # flow A0 -> A2 -> A1 -> A0: q(A0A2) = l, q(A2A1) = l - (p - k), q(A1A0) = l - p
        qa = {'02': l, 'mid': clean(add(l, neg(km))), '10': clean(add(l, neg(p)))}
        A = [('muext', qa['10'], 'den3'), ('ia1', qa['mid'], 'den2'), ('ia2', qa['02'], 'den1')]
        chA = ('X', 'E1', 'E2')
    if oB > 0:     # flow B0 -> B1 -> B2 -> B0: q(B0B1) = r, q(B1B2) = r + k, q(B2B0) = r + p
        qb = {'01': r, 'mid': clean(add(r, k)), '20': clean(add(r, p))}
        B = [('nuext', qb['20'], 'den8'), ('ib2', qb['mid'], 'den7'), ('ib1', qb['01'], 'den6')]
        chB = ('X', 'E2', 'E1')
    else:          # flow B0 -> B2 -> B1 -> B0: q(B0B2) = r, q(B2B1) = r + (p - k), q(B1B0) = r + p
        qb = {'02': r, 'mid': clean(add(r, km)), '10': clean(add(r, p))}
        B = [('nuext', qb['10'], 'den8'), ('ib1', qb['mid'], 'den7'), ('ib2', qb['02'], 'den6')]
        chB = ('X', 'E1', 'E2')
    glu = []
    for (a_, b_, q, dn) in (('ia1', 'ib1', k, 'den4'), ('ia2', 'ib2', km, 'den5')):
        glu.append('(-i_)*(d_(%s,%s)-(1-xi)*%s*%s*%s)*%s' % (a_, b_, mstr(q, 'idx', a_), mstr(q, 'idx', b_), dn, dn))
    s = 'i_^3*%s*%s*%s' % (loop(2, A, bm, cnt), loop(3, B, bm, [cnt[0]]), '*'.join(glu))
    return s, (chA, chB)


def lines_map():
    """Forcer momenta of the 8 lines in terms of loop momenta and Q"""
    return {1: 'P1', 2: 'P2', 3: 'P3', 4: 'P4', 5: 'P5', 6: 'P6', 7: 'P7', 8: 'P8'}


def colour(chains):
    vals = []
    for N in (2, 3, 4, 5):
        re_, im_ = gen.colour_value((), [], 'GG', N, loopchains=chains)
        assert im_ == 0
        vals.append(re_ * 4)          # / S2^2, S2 = 1/2 for the fundamental
    Ns = (2, 3, 4, 5)
    M = sp.Matrix([[sp.Rational(N * N - 1, 2 * N), N] for N in Ns])
    y = sp.Matrix([sp.Rational(v.numerator, v.denominator) for v in vals])
    c = M[:2, :].LUsolve(y[:2, :])
    assert M * c - y == sp.zeros(4, 1), ('colour fit', vals)
    return c[0] * C2 + c[1] * CA


HM3 = os.path.join(gen.FW, 'hm3.h')


def hm3_table(deg):
    if not os.path.exists(HM3 + '.%d' % deg):
        import hatmom as rhm
        txt = rhm.form_table(deg, name='HM3')
        open(HM3 + '.%d' % deg, 'w').write(txt)
    return open(HM3 + '.%d' % deg).read()


def program(exprs, bm, outfile, deg, oA=1, oB=1):
    body = '\n'.join('L %s = %s;' % (nm, s) for nm, s in exprs)
    ms = sorted(set(re.findall(r'\blm\d+\b', body)), key=lambda s: int(s[2:]))
    L = [gen.HDR.rstrip(), '#include- forcer.h',
         'S xi,dd,F11,F12,F13,F22,F23,F33,F1p,F2p,F3p,h11,h12,h13,h22,h23,h33,T11,T12,T13,T22,T23,T33;',
         'S den1,...,den8;', 'V KK1,KK2,KK3,kb1,kb2,kb3,p,pb;', 'CF PBAR;', 'I wq1,wq2,wq3;',
         'I muext=dd,nuext=dd,ia1=dd,ia2=dd,ib1=dd,ib2=dd;']
    if bm:
        L.append(hm3_table(deg))
        L.append('I %s;' % ','.join('%s=4' % m for m in ms))
        L.append('Set L4: %s;' % ','.join(ms))
    L.append(body)
    if bm:
        bar = {'KK1': 'kb1', 'KK2': 'kb2', 'KK3': 'kb3', 'p': 'pb'}
        L.append('repeat;\n id PBAR(wq1?,wq3?)*PBAR(wq2?,wq3?) = PBAR(wq1,wq2);\n'
                 ' id PBAR(wq1?,wq3?)*PBAR(wq3?,wq2?) = PBAR(wq1,wq2);\n'
                 ' id PBAR(wq3?,wq1?)*PBAR(wq3?,wq2?) = PBAR(wq1,wq2);\n'
                 ' id PBAR(wq1?,wq1?) = 4;\nendrepeat;')
        for x, bx in bar.items():
            for y, by in bar.items():
                L.append('id PBAR(%s,%s) = %s.%s;' % (x, y, bx, by))
        L.append('id PBAR(wq1?L4,wq2?L4) = d_(wq1,wq2);')
        for x, bx in bar.items():
            L.append('id PBAR(wq1?L4,%s) = %s(wq1);' % (x, bx))
            L.append('id PBAR(%s,wq1?L4) = %s(wq1);' % (x, bx))
        L.append('.sort')
        L.append('#$bad = 0;\nif (count(PBAR,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVERPBAR\n#terminate\n#endif')
        L.append('trace4,2;\ntrace4,3;')
    else:
        L.append('tracen,2;\ntracen,3;')
    L.append('.sort')
    if bm:
        ks = ['1', '2', '3']
        for i in ks:
            for j in ks:
                L.append('id KK%s.kb%s = kb%s.kb%s;' % (i, j, min(i, j), max(i, j)) if True else '')
            L.append('id KK%s.pb = kb%s.pb; id p.kb%s = kb%s.pb;' % (i, i, i, i))
        L.append('id p.pb = pb.pb;')
        for i in ks:
            for j in ks:
                if i <= j:
                    L.append('id kb%s.kb%s = -(F%s%s-h%s%s);' % (i, j, i, j, i, j))
            L.append('id kb%s.pb = -F%sp;' % (i, i))
        L.append('id pb.pb = -1;')
    for i in ['1', '2', '3']:
        for j in ['1', '2', '3']:
            if i <= j:
                L.append('id KK%s.KK%s = -F%s%s;' % (i, j, i, j))
        L.append('id KK%s.p = -F%sp;' % (i, i))
    L.append('id p.p = -1;')
    L.append('id dd = 4-2*ep;')
    L.append('.sort')
    if bm:
        L.append('Multiply h11*h12*h13*h22*h23*h33;\n'
                 'id h11^n1?*h12^n2?*h13^n3?*h22^n4?*h23^n5?*h33^n6? = HM3(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);')
        for (i, j) in (('1', '1'), ('1', '2'), ('1', '3'), ('2', '2'), ('2', '3'), ('3', '3')):
            L.append('id T%s%s = F%s%s - F%sp*F%sp;' % (i, j, i, j, i, j))
        L.append('.sort')
    # loop momenta: l = P1, k = P4, r = P6, p = Q
    L.append('id F11 = p1.p1; id F12 = p1.p4; id F13 = p1.p6; id F22 = p4.p4; id F23 = p4.p6; id F33 = p6.p6;')
    L.append('id F1p = p1.Q; id F2p = p4.Q; id F3p = p6.Q;')
    L.append(' '.join('id den%d^n? = (-1)^n*p%d.p%d^-n;' % (i, i, i) for i in range(1, 9)))
    # vertex structure of the actual graph (lines p1..p8 = den1..den8 as assigned in graph())
    vA = 'vx(Q,p3,-p1)*vx(p1,-p2,-p4)*vx(p2,-p3,-p5)' if oA > 0 else 'vx(Q,p3,-p1)*vx(p1,-p2,-p5)*vx(p2,-p3,-p4)'
    vB = 'vx(p4,p6,-p7)*vx(p5,p7,-p8)*vx(p8,-p6,-Q)' if oB > 0 else 'vx(p8,-p6,-Q)*vx(p5,p6,-p7)*vx(p4,p7,-p8)'
    L.append('Multiply %s*%s;' % (vA, vB))
    L.append('.sort')
    L.append('#$bad = 0;\nif (' + ('match(HM3(?a))||' if bm else '') + 'count(KK1,1,KK2,1,KK3,1,kb1,1,kb2,1,kb3,1,p,1,pb,1,h11,1,h12,1,h13,1,'
             'h22,1,h23,1,h33,1,T11,1,T12,1,T13,1,T22,1,T23,1,T33,1,F11,1,F12,1,F13,1,F22,1,F23,1,F33,1,F1p,1,'
             'F2p,1,F3p,1,den1,1,den2,1,den3,1,den4,1,den5,1,den6,1,den7,1,den8,1)) $bad = 1;\n.sort\n'
             '#if `$bad\' != 0\n#message LEFTOVER\n#terminate\n#endif')
    L.append('#call Forcer(msbarexpand=%d,keepzeta2)\nB ep;' % gen.MSBAR + '\n.sort\nFormat nospaces;\nFormat 250;')
    for nm, _ in exprs:
        L.append('#write <%s> "%s=%%E;", %s' % (outfile, nm, nm))
    L.append('.end')
    return '\n'.join(L) + '\n'


def main():
    sch = sys.argv[1]
    bm = sch == 'B'
    gen.EPMAX = 0
    gen.MSBAR = int(os.environ.get('J5N_MSBAR', '5'))
    deg = int(os.environ.get('J5N_HMDEG', '5'))
    # PT = transverse coefficient (times i): (gbar + pbar pbar)/3 (BMHV), (g + p p)/(d-1) (NDR), as in j5n.py
    projs = {'PT': '(1/3)*(PBAR(muext,nuext)+p(muext)*p(nuext))' if bm else 'rat(1,3-2*ep)*(d_(muext,nuext)+p(muext)*p(nuext))'}
    t0 = time.time()
    tot = {pn: 0 for pn in projs}
    out = []
    for oA, oB in itertools.product((1, -1), repeat=2):
        s, ch = graph(oA, oB, bm)
        col = colour(list(ch))
        exprs = [('F%s' % pn, '%s*%s' % (pr, s)) for pn, pr in projs.items()]
        tag = 'F_%s_%d_%d' % (sch, oA, oB)
        prog = program(exprs, bm, tag + '.res', deg, oA, oB)
        cache = os.path.join(gen.FW, tag + '.res')
        old = os.path.join(gen.FW, tag + '.frm')
        if os.path.exists(cache + '.ok') and os.path.exists(old) and open(old).read() == prog:
            txt = open(cache).read()
        else:
            t1 = time.time()
            txt = gen.run_form(prog, tag)
            open(cache + '.ok', 'w').write('ok')
            print('   FORM %s %.1fs' % (tag, time.time() - t1), flush=True)
        res = gen.parse(txt)
        val = {}
        for pn in projs:
            v = sp.expand(sp.Rational(1, 2) * col * S2 ** 2 * res['F%s' % pn])
            v = sp.expand(sum(sp.expand(v * (-3 * ep * Ls) ** n / sp.factorial(n)) for n in range(4)))
            v = sp.Add(*[t for t in sp.Add.make_args(v) if t.as_coeff_exponent(ep)[1] <= 0])
            val[pn] = sp.expand(v)
        print('orientation', oA, oB, 'colour', col, flush=True)
        out.append(('F two triangles oA=%d oB=%d' % (oA, oB), 3, val))
    pickle.dump(out, open(os.path.join(HERE, 'res3_GG%s_F.pkl' % sch), 'wb'))
    print('total %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
