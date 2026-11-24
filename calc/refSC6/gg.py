"""refSC6: independent recomputation of the BMHV gluon two-point function in the S2 colours at two loops
(two-loop graphs with one fermion loop + one-loop graphs with one BM one-loop counterterm), Taylor-expanded to
O(phat^2) at fixed external pbar (Forcer external Q = pbar).  Graphs, momenta, colour and Feynman rules are written
out by hand below (nothing imported from calc/trackSC6, calc/trackL8, calc/refL8).

Conventions: Peskin, Minkowski, g stripped, a = g^2/16pi^2 per loop.
  gluon prop  -i[g - (1-xi) q q/q^2]/q^2 ; fermion prop i qslash/q^2 ; fermion vertex i gammabar^mu T^a P_R (BMHV)
  V3 f^{abc}[g^{mn}(k-q)^r + g^{nr}(q-r)^m + g^{rm}(r-k)^n]  (incoming (a,m,k),(b,n,q),(c,r,r))
  closed fermion loop: -1 x Tr; P_R -> 1/2 (gamma5-odd part cannot contribute to GG).
  BMHV: every fermion propagator is sandwiched between X P_R vertices with X an odd product of barred gammas, so
  only the barred part of the propagator numerator survives; the trace is then a trace of barred gammas with all
  indices open = 4 x (sum over pairings) with the metric read as gbar.
  BM 2004.14398 one-loop counterterms (read off eqs. (SingularCT1Loop_NoScalarContrib), (FiniteCT1Loop)):
    S2 GG: -(2S2/3ep) Sbar_GG - (S2/3ep) int 1/2 Gbar dhat^2 Gbar + (S2/6)(5 Sbar_GG - int G d^2 G)
       vertex i S2 [ (2/3ep - 5/6) (gbar qbar^2 - qbar qbar) + (1/3ep) gbar qhat^2 + (1/3) gbar qbar^2 ]
    S2 GGG: (-2/3ep + 1/6) x barred tree V3 ;  fermion kinetic i (-xi/ep + (5+xi)/6) C2 qbarslash P_R ;
    fermion vertex (-xi C2/ep - (3+xi)/4 CA/ep) x tree.  (GGGG counterterms give scaleless tadpoles in GG.)
Each loop: Wick rotation factor i; then Minkowski dots -> -Euclidean dots; Forcer MSbar normalization.
Diagram value D (sum of Feynman graphs) = i Pi;  Pi = -i D.
Usage: python3 -I gg.py run|show  [graph names]"""
import os, sys, re, subprocess, pickle
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
FW = os.path.join(HERE, 'fw')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read().replace('WorkSpace 10M', 'WorkSpace 40M')


# ------------------------------------------------------------------------------------------- momenta
def vfull(q, I, mode):
    """q: dict over 'k1','k2','p' -> coefficient; full d-dim vector with index I"""
    t = []
    for k, c in q.items():
        if k == 'p':
            t.append('(%d)*(pb(%s)+lam*ph(%s))' % (c, I, I) if mode == 'bm' else '(%d)*pb(%s)' % (c, I))
        else:
            t.append('(%d)*%s(%s)' % (c, k, I))
    return '(' + '+'.join(t) + ')'


def vbar(q, I):
    return '(' + '+'.join('(%d)*%s(%s)' % (c, {'k1': 'kb1', 'k2': 'kb2', 'p': 'pb'}[k], I) for k, c in q.items()) + ')'


def slash(q, mode):
    nm = ({'k1': 'kb1', 'k2': 'kb2', 'p': 'pb'} if mode == 'bm' else {'k1': 'k1', 'k2': 'k2', 'p': 'pb'})
    return '(' + '+'.join('(%d)*g_(1,%s)' % (c, nm[k]) for k, c in q.items()) + ')'


LINES = {'k1': 'den1', 'k1-p': 'den2', 'k2': 'den3', 'k2-p': 'den4', 'k1-k2': 'den5'}
QOF = {'k1': {'k1': 1}, 'k1-p': {'k1': 1, 'p': -1}, 'k2': {'k2': 1}, 'k2-p': {'k2': 1, 'p': -1},
       'k1-k2': {'k1': 1, 'k2': -1}, 'p-k2': {'p': 1, 'k2': -1}, 'p-k1': {'p': 1, 'k1': -1},
       '-k1': {'k1': -1}, '-k2': {'k2': -1}, 'k2-p': {'k2': 1, 'p': -1}, 'k1-p': {'k1': 1, 'p': -1},
       'p': {'p': 1}, '-p': {'p': -1}}


def den(line, mode):
    """1/q^2 (Minkowski) for a kite line; lines through p are Taylor expanded in phat (lam counts phat)"""
    key = {'p-k2': 'k2-p', 'p-k1': 'k1-p'}.get(line, line)
    D = LINES[key]
    if mode == 'bm' and key in ('k1-p', 'k2-p'):
        U = 'k1.ph' if key == 'k1-p' else 'k2.ph'
        X = '(lam^2*ph.ph-2*lam*%s)' % U
        return '%s*(1-%s*%s+%s^2*%s^2-%s^3*%s^3+%s^4*%s^4)' % (D, X, D, X, D, X, D, X, D)
    return D


def gprop(I, J, line, mode):
    q = QOF[line]
    return '(-i_)*(d_(%s,%s)-(1-xi)*%s*%s*%s)*%s' % (I, J, vfull(q, I, mode), vfull(q, J, mode), den(line, mode),
                                                   den(line, mode))


def v3(legs, mode, barred=False):
    """legs: [(index, momentum-key incoming)] x3; colour handled separately"""
    (I, a), (J, b), (K, c) = legs
    qa, qb, qc = QOF[a], QOF[b], QOF[c]

    def diff(x, y):
        o = dict(x)
        for k, v in y.items():
            o[k] = o.get(k, 0) - v
        return {k: v for k, v in o.items() if v}
    if barred:
        g = lambda x, y: 'gb(%s,%s)' % (x, y)
        v = lambda q, x: vbar(q, x)
    else:
        g = lambda x, y: 'd_(%s,%s)' % (x, y)
        v = lambda q, x: vfull(q, x, mode)
    return '(%s*%s+%s*%s+%s*%s)' % (g(I, J), v(diff(qa, qb), K), g(J, K), v(diff(qb, qc), I),
                                    g(K, I), v(diff(qc, qa), J))


def ftrace(items, mode):
    """items: list of ('v', index) vertices and ('s', line) propagators in matrix order.
    returns (trace string, list of denominators)"""
    s, dens = [], []
    for kind, x in items:
        if kind == 'v':
            s.append('i_*g_(1,%s)' % x)
        elif kind == 's':
            s.append('i_*%s' % slash(QOF[x], mode)); dens.append(den(x, mode))
        elif kind == 'k':           # kinetic counterterm insertion i c qbarslash (coefficient separate)
            s.append('i_*%s' % slash(QOF[x], mode))
    return '*'.join(s), dens


# ------------------------------------------------------------------------------------------- graphs
# colour: dict over 'C2S2','CAS2' (two-loop) or explicit symbolic factor string (CT graphs); 'swap': graph + its
# mirror (E1 <-> E2, p -> -p) which equals the graph with the Pbh/Phb projections exchanged.
def graphs(mode):
    G = {}
    # --- two-loop, fermion loop with internal gluon
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('v', 'S'), ('s', 'k2-p'), ('v', 'nu'), ('s', 'k2'), ('v', 'R'),
                     ('s', 'k1')], mode)
    G['G1'] = dict(L=2, w='1', col='(C2-CA/2)*S2', ferm=1, trace=tr, rest=ds + [gprop('R', 'S', 'k1-k2', mode)])
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('v', 'nu'), ('s', 'k1'), ('v', 'S'), ('s', 'k2'), ('v', 'R'),
                     ('s', 'k1')], mode)
    G['G2'] = dict(L=2, w='1', col='C2*S2', ferm=1, trace=tr, rest=ds + [gprop('R', 'S', 'k1-k2', mode)])
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('v', 'S'), ('s', 'k2-p'), ('v', 'R'), ('s', 'k1-p'), ('v', 'nu'),
                     ('s', 'k1')], mode)
    G['G3'] = dict(L=2, w='1', col='C2*S2', ferm=1, trace=tr, rest=ds + [gprop('R', 'S', 'k1-k2', mode)])
    # --- triangle (E1) + V3 (E2), colour Tr[T^a T^y T^x] f^{b x y} = -(i/2) CA S2 ; mirror graph via swap
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('v', 'S'), ('s', 'k1-k2'), ('v', 'R'), ('s', 'k1')], mode)
    G['G4'] = dict(L=2, w='1', col='(-i_/2)*CA*S2', ferm=1, trace=tr, swap=True,
                   rest=ds + [gprop('R', 'R3', 'k2', mode), gprop('S', 'S3', 'p-k2', mode),
                              v3([('nu', '-p'), ('R3', 'k2'), ('S3', 'p-k2')], mode)])
    # --- fermion bubble on a gluon line of the gluon loop, colour CA S2, weight 1
    tr, ds = ftrace([('v', 'A'), ('s', 'k1-k2'), ('v', 'Cc'), ('s', 'k1')], mode)
    G['G6'] = dict(L=2, w='1', col='CA*S2', ferm=1, trace=tr,
                   rest=ds + [v3([('mu', 'p'), ('A1', '-k2'), ('B1', 'k2-p')], mode),
                              gprop('A1', 'A', 'k2', mode), gprop('Cc', 'Cc2', 'k2', mode),
                              gprop('B1', 'B2', 'p-k2', mode),
                              v3([('nu', '-p'), ('Cc2', 'k2'), ('B2', 'p-k2')], mode)])
    # --- one loop, counterterm insertions
    bm = mode == 'bm'
    v3s = '(S2*(-2/3*epi%s))' % ('+1/6' if bm else '')
    G['C1'] = dict(L=1, w='1/2', col='CA*' + v3s, ferm=0, trace=None, swap=True,
                   rest=[v3([('mu', 'p'), ('A1', '-k1'), ('B1', 'k1-p')], mode),
                         gprop('A1', 'A2', 'k1', mode), gprop('B1', 'B2', 'p-k1', mode),
                         v3([('nu', '-p'), ('A2', 'k1'), ('B2', 'p-k1')], mode, barred=bm)])
    if bm:
        gs = ('i_*S2*((2/3*epi-5/6)*(gb(X1,X2)*kb1.kb1-kb1(X1)*kb1(X2))+(1/3)*epi*gb(X1,X2)*(k1.k1-kb1.kb1)'
              '+(1/3)*gb(X1,X2)*kb1.kb1)')
    else:
        gs = 'i_*S2*(2/3)*epi*(d_(X1,X2)*k1.k1-k1(X1)*k1(X2))'
    G['C3'] = dict(L=1, w='1', col='CA', ferm=0, trace=None,
                   rest=[v3([('mu', 'p'), ('A1', '-k1'), ('B1', 'k1-p')], mode),
                         gprop('A1', 'X1', 'k1', mode), gs, gprop('X2', 'A2', 'k1', mode),
                         gprop('B1', 'B2', 'p-k1', mode),
                         v3([('nu', '-p'), ('A2', 'k1'), ('B2', 'p-k1')], mode)])
    fv = '(C2*(-xi)*epi+CA*(-3/4-xi/4)*epi)'
    fk = '(C2*(-xi*epi%s))' % ('+5/6+xi/6' if bm else '')
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('v', 'nu'), ('s', 'k1')], mode)
    G['C4'] = dict(L=1, w='1', col='S2*' + fv, ferm=1, trace=tr, rest=ds, swap=True)
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('v', 'nu'), ('s', 'k1'), ('k', 'k1'), ('s', 'k1')], mode)
    G['C6'] = dict(L=1, w='1', col='S2*' + fk, ferm=1, trace=tr, rest=ds)
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('k', 'k1-p'), ('s', 'k1-p'), ('v', 'nu'), ('s', 'k1')], mode)
    G['C7'] = dict(L=1, w='1', col='S2*' + fk, ferm=1, trace=tr, rest=ds)
    # --- plain one-loop fermion bubble (normalization / one-loop checks)
    tr, ds = ftrace([('v', 'mu'), ('s', 'k1-p'), ('v', 'nu'), ('s', 'k1')], mode)
    G['B1'] = dict(L=1, w='1', col='S2', ferm=1, trace=tr, rest=ds)
    return G


PROJ = {'ndr': {'Pg': 'd_(mu,nu)', 'Pbb': 'pb(mu)*pb(nu)'},
        'bm': {'Pgb': 'gb(mu,nu)', 'Pbb': 'pb(mu)*pb(nu)', 'Pgh': '(d_(mu,nu)-gb(mu,nu))',
               'Phh': 'lam^2*ph(mu)*ph(nu)', 'Pbh': 'lam*pb(mu)*ph(nu)', 'Phb': 'lam*ph(mu)*pb(nu)'}}
LMAX = {'Phh': 4}


def gbrules():
    vm = {'k1': 'kb1', 'k2': 'kb2', 'kb1': 'kb1', 'kb2': 'kb2', 'pb': 'pb', 'ph': None}
    r = []
    for v, b in vm.items():
        r.append('id gb(i?,%s) = %s;' % (v, '%s(i)' % b if b else '0'))
        r.append('id gb(%s,i?) = %s;' % (v, '%s(i)' % b if b else '0'))
    for v, b in vm.items():
        for w, c in vm.items():
            r.append('id gb(%s,%s) = %s;' % (v, w, '%s.%s' % (b, c) if b and c else '0'))
    r += ['id gb(i?,j?)*gb(j?,l?) = gb(i,l);', 'id gb(i?,j?)*gb(l?,j?) = gb(i,l);',
          'id gb(j?,i?)*gb(j?,l?) = gb(i,l);', 'id gb(i?,i?) = 4;']
    return '\n'.join(r)


def program(name, g, mode, tag):
    proj = PROJ[mode]
    L = g['L']
    pre = '(%s)*(%s)*i_^%d%s' % (g['w'], g['col'], L, '*(-1)*(1/2)' if g['ferm'] else '')
    lines = [HDR.rstrip(), '#include- forcer.h',
             'S xi,epi,dd,C2,CA,S2,eta,lam,H11,H12,H22,U1,U2,G11,G12,G22,phh,den1,...,den5,n1,...,n5;',
             'V k1,k2,kb1,kb2,pb,ph;', 'T gb(symmetric);',
             'I mu=dd,nu=dd,R=dd,S=dd,A=dd,Cc=dd,R3=dd,S3=dd,A1=dd,B1=dd,Cc2=dd,B2=dd,A2=dd,X1=dd,X2=dd,i=dd,j=dd,l=dd;',
             'Dimension dd;']
    if mode == 'bm':
        lines.append('#include- moments.h')
    names = []
    for pn in proj:
        names.append('X' + pn)
        lines.append('L X%s = %s*%s;' % (pn, pre, g['trace'] if g['trace'] else '1'))
    if g['trace']:
        lines.append('tracen,1;\n.sort')
        if mode == 'bm':
            lines.append('id d_(i?,j?) = gb(i,j);\n.sort')
    for pn, ps in proj.items():
        lines.append('if (expression(X%s)) Multiply %s;' % (pn, ps))
    lines.append('.sort')
    trunc = '\n'.join('if (expression(X%s) && (count(lam,1) > %d)) discard;' % (pn, LMAX.get(pn, 2)) for pn in proj)
    for f in g['rest']:
        lines.append('Multiply %s;' % f)
        if mode == 'bm':
            lines.append(trunc)
            lines.append('repeat;\n%s\nendrepeat;' % gbrules())
        lines.append('.sort')
    if mode == 'bm':
        lines.append('repeat;\n%s\nendrepeat;\n.sort' % gbrules())
        lines.append('#$bad = 0;\nif (count(gb,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER-gb\n'
                     '#terminate\n#endif')
        lines.append('id kb1.k1 = kb1.kb1; id kb1.k2 = kb1.kb2; id kb2.k1 = kb1.kb2; id kb2.k2 = kb2.kb2;\n'
                     'id kb1.ph = 0; id kb2.ph = 0; id pb.ph = 0;\n'
                     'id kb1.kb1 = k1.k1-H11; id kb1.kb2 = k1.k2-H12; id kb2.kb2 = k2.k2-H22;\n'
                     'id kb1.pb = k1.pb; id kb2.pb = k2.pb; id k1.ph = U1; id k2.ph = U2; id ph.ph = phh;\n.sort')
        lines.append('#$bad = 0;\nif (count(kb1,1,kb2,1,ph,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n'
                     '#message LEFTOVER-hatvec\n#terminate\n#endif')
        lines.append('Multiply U1*U2*H11*H12*H22;\n'
                     'id U1^n1?*U2^n2?*H11^n3?*H12^n4?*H22^n5? = HT(n1-1,n2-1,n3-1,n4-1,n5-1);\n.sort')
        lines.append('#$bad = 0;\nif (match(HT(?a))) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER-HT\n'
                     '#terminate\n#endif')
        lines.append('id G11 = k1.k1+k1.pb^2; id G12 = k1.k2+k1.pb*k2.pb; id G22 = k2.k2+k2.pb^2;\n'
                     'id phh = -eta; id lam = 1;\n.sort')
    lines.append('id pb.pb = -1;')
    if L == 2:
        lines.append('id k1.k1 = -p1.p1; id k1.k2 = -p1.p3; id k2.k2 = -p3.p3; id k1.pb = -p1.Q; id k2.pb = -p3.Q;')
        lines.append('id den1^n1? = (-1)^n1*p1.p1^-n1; id den2^n1? = (-1)^n1*p2.p2^-n1; '
                     'id den3^n1? = (-1)^n1*p3.p3^-n1; id den4^n1? = (-1)^n1*p4.p4^-n1; '
                     'id den5^n1? = (-1)^n1*p5.p5^-n1;')
        lines.append('id dd = 4-2*ep;\n.sort')
        lines.append('Multiply vx(Q,-p1,-p2)*vx(p1,-p3,-p5)*vx(p2,p5,-p4)*vx(p3,p4,-Q);')
    else:
        lines.append('id k1.k1 = -p1.p1; id k1.pb = -p1.Q;')
        lines.append('id den1^n1? = (-1)^n1*p1.p1^-n1; id den2^n1? = (-1)^n1*p2.p2^-n1;')
        lines.append('id dd = 4-2*ep;\n.sort')
        lines.append('Multiply vx(Q,-p1,-p2)*vx(p1,p2,-Q);')
    lines.append('.sort')
    lines.append('#$bad = 0;\nif (count(k1,1,k2,1,pb,1,dd,1,H11,1,H12,1,H22,1,U1,1,U2,1,G11,1,G12,1,G22,1,'
                 'den1,1,den2,1,den3,1,den4,1,den5,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER\n'
                 '#terminate\n#endif')
    lines.append('#call Forcer(msbarexpand=4,keepzeta2)\nB ep;\n.sort\nFormat nospaces;\nFormat 250;')
    for nm in names:
        lines.append('#write <%s.res> "%s=%%E;", %s' % (tag, nm, nm))
    lines.append('.end')
    return '\n'.join(lines) + '\n'


def run(name, mode):
    G = graphs(mode)[name]
    tag = '%s_%s' % (name, mode)
    os.makedirs(FW, exist_ok=True)
    out = os.path.join(FW, tag + '.res')
    pk = os.path.join(FW, tag + '.pkl')
    if os.path.exists(pk):
        return pickle.load(open(pk, 'rb'))
    open(os.path.join(FW, tag + '.frm'), 'w').write(program(name, G, mode, tag))
    if os.path.exists(out):
        os.remove(out)
    r = subprocess.run([FORM, '-q', '-p', FORCER + ':' + HERE, tag + '.frm'], cwd=FW, capture_output=True, text=True)
    open(os.path.join(FW, tag + '.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode != 0 or not os.path.exists(out):
        sys.stderr.write(r.stdout[-3000:])
        raise RuntimeError(tag)
    res = parse(open(out).read())
    if G.get('swap'):
        sw = {'XPbh': 'XPhb', 'XPhb': 'XPbh'}
        res = {k: sp.expand(v + res[sw.get(k, k)]) for k, v in res.items()}
    pickle.dump(res, open(pk, 'wb'))
    return res


def parse(txt):
    loc = {s: sp.Symbol(s) for s in ('ep', 'xi', 'z2', 'z3', 'z4', 'z5', 'epi', 'C2', 'CA', 'S2', 'eta')}
    out = {}
    for st in txt.replace('\n', '').replace(' ', '').split(';'):
        if not st:
            continue
        nm, ex = st.split('=', 1)
        e = sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=loc)
        e = sp.expand(e.subs(loc['epi'], 1 / loc['ep']))
        out[nm] = e
    return out


if __name__ == '__main__':
    import time
    mode = sys.argv[1]
    for nm in sys.argv[2:]:
        t0 = time.time()
        run(nm, mode)
        print('%s %s done %.1fs' % (nm, mode, time.time() - t0), flush=True)
