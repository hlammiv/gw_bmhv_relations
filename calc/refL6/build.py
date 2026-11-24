"""refL6: amplitudes -> FORM/Forcer programs.  Own code (Peskin Minkowski rules written out here; nothing imported
from calc/trackL*, calc/refL*).

Rules (g stripped, colour separately): fermion prop i qslash/q^2, fermion vertex i gamma^mu T^a; gluon prop
-i[g - (1-xi) q q/q^2]/q^2; 3g vertex f^{abc}[g^{mn}(k-p)^r + g^{nr}(p-q)^m + g^{rm}(q-k)^n] (incoming);
4g -i[f^{abe}f^{cde}(g^{mr}g^{ns}-g^{ms}g^{nr}) + f^{ace}f^{bde}(g^{mn}g^{rs}-g^{ms}g^{nr})
     + f^{ade}f^{bce}(g^{mn}g^{rs}-g^{mr}g^{ns})];
ghost prop i/q^2, ghost vertex -f^{abc} p_out^mu (a outgoing ghost line, b gluon, c incoming ghost line);
closed ghost loop -1; each loop: Wick rotation i x (Forcer measure e^{ep gamma} d^dk/pi^{d/2}), a = g^2/16pi^2.
BMHV: fermion vertices gamma-bar (index projected with PB), propagators kbar-slash (hat part drops between chiral
vertices), 4-dim trace; Yang-Mills d-dimensional.  NDR: d-dim trace (P_R drops for an open line, vector-like).
One-loop counterterm vertices = coefficient x tree vertex (textbook MSbar Z's; BMHV finite (5+xi)/6 C2 in the
kinetic one, BM 2004.14398).
"""
import os, re, subprocess
import sympy as sp
from fractions import Fraction as Fr
import graphs as G
import colour

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()
k1, k2, P = G.k1, G.k2, G.P


def CTC(t, bm):
    return {'Fk': '(cC2*(-xi*epi%s))' % ('+(5+xi)/6' if bm else ''),
            'Fv': '(cC2*(-xi*epi)+cCA*(-(3+xi)/4*epi))',
            'Gg': '(cCA*(13/6-xi/2)*epi)',
            '3c': '(cCA*(17/12-3*xi/4)*epi)',
            'Ck': '(cCA*(3/4-xi/4)*epi)',
            'Cv': '(cCA*(-xi/2)*epi)'}[t]


def fs(c):
    c = Fr(c)
    return '(%d)' % c.numerator if c.denominator == 1 else '(%d/%d)' % (c.numerator, c.denominator)


def vec(q, idx=None, bar=False):
    q = sp.expand(q)
    names = {k1: 'K1B' if bar else 'K1', k2: 'K2B' if bar else 'K2', P: 'PE'}
    t = []
    for s, nm in names.items():
        c = q.coeff(s)
        if c != 0:
            t.append('%s*%s' % (fs(Fr(str(c))), nm if idx is None else '%s(%s)' % (nm, idx)))
    return '(' + '+'.join(t) + ')' if t else '0'


def slash(q, bar):
    q = sp.expand(q)
    names = {k1: 'K1B' if bar else 'K1', k2: 'K2B' if bar else 'K2', P: 'PE'}
    t = ['%s*g_(1,%s)' % (fs(Fr(str(q.coeff(s)))), nm) for s, nm in names.items() if q.coeff(s) != 0]
    return '(' + '+'.join(t) + ')' if t else '0'


def dot(a, b):
    return '(%s.%s)' % (vec(a), vec(b)) if False else '(' + '+'.join(
        '%s*%s.%s' % (fs(Fr(str(sp.expand(a).coeff(x) * sp.expand(b).coeff(y)))), nx_, ny_)
        for x, nx_ in ((k1, 'K1'), (k2, 'K2'), (P, 'PE')) for y, ny_ in ((k1, 'K1'), (k2, 'K2'), (P, 'PE'))
        if sp.expand(a).coeff(x) * sp.expand(b).coeff(y) != 0) + ')'


class Amp:
    pass


def amplitude(g, scheme, inject, mode):
    """mode 'V' vertex, 'S' fermion SE, 'G' ghost SE"""
    bm = scheme == 'B'
    mom, loops = G.route(g, inject)
    cnt = [0]

    def fresh(p):
        cnt[0] += 1
        return '%s%d' % (p, cnt[0])
    E = g.edges
    ext = G.EXTK
    # colour label and Lorentz index of each half-edge (node, leg)
    clab, lidx = {}, {}
    for i, (k, u, v, hu, hv) in enumerate(E):
        lab = 'e%d' % i
        if u in ext or v in ext:
            x = u if u in ext else v
            lab = {'Xg': 'X', 'Xc': 'Xb', 'Xcb': 'Xa'}.get(x, 'e%d' % i)
        clab[(u, hu)] = clab[(v, hv)] = lab
        if k == 'g':
            if u == 'Xg' or v == 'Xg':
                lidx[(u, hu)] = lidx[(v, hv)] = 'muext'
            else:
                lidx[(u, hu)] = fresh('jx')
                lidx[(v, hv)] = fresh('jx')
    # identify colour labels across two-point counterterm vertices (colour delta)
    for n, t in g.nodes.items():
        if t in ('Gg', 'Ck'):
            a, b = clab[(n, 0)], clab[(n, 1)]
            keep, drop = (a, b) if a.startswith('X') else (b, a)
            for key in clab:
                if clab[key] == drop:
                    clab[key] = keep

    def edge_at(n, leg):
        for i, (k, u, v, hu, hv) in enumerate(E):
            if (u, hu) == (n, leg):
                return i, 'u'
            if (v, hv) == (n, leg):
                return i, 'v'
        raise KeyError

    def inc(n, leg):          # momentum flowing into node n through leg
        i, end = edge_at(n, leg)
        return mom[i] if end == 'v' else -mom[i]
    fac = ['i_^%d' % loops, '(-1)^%d' % G.ghost_loops(g), fs(g.weight)]
    for i, (k, u, v, hu, hv) in enumerate(E):
        if u in ext or v in ext:
            continue
        q = mom[i]
        if k == 'g':
            a, b = lidx[(u, hu)], lidx[(v, hv)]
            fac.append('(-i_)*(d_(%s,%s)-(1-xi)*%s*%s*DE%d)*DE%d' % (a, b, vec(q, a), vec(q, b), i, i))
        elif k == 'c':
            fac.append('i_*DE%d' % i)
    fstruct = []
    four = None
    for n, t in g.nodes.items():
        if t in ('3', '3c'):
            ii = [lidx[(n, l)] for l in range(3)]
            kk = [inc(n, l) for l in range(3)]
            fstruct.append(tuple(clab[(n, l)] for l in range(3)))
            fac.append('(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)' % (
                ii[0], ii[1], vec(kk[0] - kk[1], ii[2]), ii[1], ii[2], vec(kk[1] - kk[2], ii[0]),
                ii[2], ii[0], vec(kk[2] - kk[0], ii[1])))
            if t == '3c':
                fac.append(CTC(t, bm))
        elif t == '4':
            m_, n_, r_, s_ = [lidx[(n, l)] for l in range(4)]
            a, b, c, d = [clab[(n, l)] for l in range(4)]
            e = 'q' + n
            dd = lambda x, y: 'd_(%s,%s)' % (x, y)
            four = [([(a, b, e), (c, d, e)], '(-i_)*(%s*%s-%s*%s)' % (dd(m_, r_), dd(n_, s_), dd(m_, s_), dd(n_, r_))),
                    ([(a, c, e), (b, d, e)], '(-i_)*(%s*%s-%s*%s)' % (dd(m_, n_), dd(r_, s_), dd(m_, s_), dd(n_, r_))),
                    ([(a, d, e), (b, c, e)], '(-i_)*(%s*%s-%s*%s)' % (dd(m_, n_), dd(r_, s_), dd(m_, r_), dd(n_, s_)))]
        elif t in ('C', 'Cv'):
            i0, end = edge_at(n, 0)          # cout leg: ghost line leaves n
            assert end == 'u'
            pout = mom[i0]
            fstruct.append((clab[(n, 0)], clab[(n, 2)], clab[(n, 1)]))
            fac.append('(-1)*%s' % vec(pout, lidx[(n, 2)]))
            if t == 'Cv':
                fac.append(CTC(t, bm))
        elif t == 'Ck':
            q = inc(n, 1)
            fac.append('i_*%s*%s' % (dot(q, q), CTC(t, bm)))
        elif t == 'Gg':
            q = inc(n, 0)
            a, b = lidx[(n, 0)], lidx[(n, 1)]
            fac.append('i_*(-%s*d_(%s,%s)+%s*%s)*%s' % (dot(q, q), a, b, vec(q, a), vec(q, b), CTC(t, bm)))
    # fermion line: from Xpsi follow arrows to Xpsibar
    line, chain = [], []
    if 'Xpsi' in g.nodes:
        nxt = {u: (i, v) for i, (k, u, v, hu, hv) in enumerate(E) if k == 'f'}
        cur = 'Xpsi'
        seq = []
        while True:
            i, v = nxt[cur]
            if v == 'Xpsibar':
                break
            seq.append((v, i))          # vertex v entered by edge i
            cur = v
        assert len(seq) == sum(1 for t in g.nodes.values() if t in G.FERM)
        items = []
        for pos, (n, i_in) in enumerate(seq):
            t = g.nodes[n]
            if pos > 0:
                items.append('i_*%s*DE%d' % (slash(mom[i_in], bm), i_in))
            if t in ('F', 'Fv'):
                gi = lidx[(n, 2)]
                if bm:
                    m = fresh('mb')
                    items.append(('i_*g_(1,%s)*PB(%s,%s)' % (m, m, gi), m))
                else:
                    items.append('i_*g_(1,%s)' % gi)
                if t == 'Fv':
                    items.append(CTC(t, bm))
                chain.append(clab[(n, 2)])
            elif t == 'Fk':
                items.append('i_*%s*%s' % (slash(mom[i_in], bm), CTC(t, bm)))
        # matrix order: psibar end on the left
        items = items[::-1]
        chain = chain[::-1]
        line = [x if isinstance(x, str) else x[0] for x in items]
    A = Amp()
    A.g, A.mom, A.loops = g, mom, loops
    A.pref = '*'.join(fac)
    A.line = '*'.join(line) if line else '1'
    deg = loops
    A.terms = []
    for extra, lor in (four or [([], '1')]):
        cf = colour.fit(chain, fstruct + extra, mode, deg)
        names = colour.bnames(deg, mode)
        s = '+'.join('(%s+i_*%s)*%s' % (fs(re_), fs(im_), nm) for (re_, im_), nm in zip(cf, names) if re_ or im_)
        if s:
            A.terms.append((s, lor))
    A.forcer = forcer_topology(g, mom, inject)
    return A


def forcer_topology(g, mom, inject):
    """merge lines through two-valent internal vertices without external momentum; return None if scaleless
    (self-loop or no momentum flow), else dict with vx string, DE substitutions, k1/k2 substitution"""
    ext = G.EXTK
    E = g.edges
    internal = [n for n in g.nodes if n not in ext]
    ie = [i for i, e in enumerate(E) if e[1] not in ext and e[2] not in ext]
    inj = {n: 0 for n in internal}
    for i, (k, u, v, hu, hv) in enumerate(E):
        if u in ext:
            inj[v] += inject[u]
        if v in ext:
            inj[u] += inject[v]
    if all(sp.expand(x) == 0 for x in inj.values()):
        return None
    deg = {n: 0 for n in internal}
    for i in ie:
        deg[E[i][1]] += 1
        deg[E[i][2]] += 1
    uf = {i: i for i in ie}

    def find(x):
        while uf[x] != x:
            x = uf[x]
        return x
    for n in internal:
        if deg[n] == 2 and sp.expand(inj[n]) == 0:
            a, b = [i for i in ie if n in (E[i][1], E[i][2])]
            ra, rb = find(a), find(b)
            if ra != rb:
                uf[ra] = rb
            else:
                return None          # closed cycle of two-valent vertices
    classes = {}
    for i in ie:
        classes.setdefault(find(i), []).append(i)
    keepv = [n for n in internal if not (deg[n] == 2 and sp.expand(inj[n]) == 0)]
    line_of, sign_of, mline = {}, {}, {}
    for j, (r, es) in enumerate(sorted(classes.items())):
        m = mom[es[0]]
        mline[j] = m
        for i in es:
            line_of[i] = j
            if sp.expand(mom[i] - m) == 0:
                sign_of[i] = 1
            elif sp.expand(mom[i] + m) == 0:
                sign_of[i] = -1
            else:
                raise RuntimeError('class momentum mismatch')
        ends = []
        for i in es:
            for x in (E[i][1], E[i][2]):
                if x in keepv:
                    ends.append(x)
        if len(set(ends)) < 2:
            return None              # self-loop after merging: scaleless
    vxs = []
    for n in keepv:
        args = []
        for i in ie:
            if E[i][2] == n:
                s = sign_of[i]
            elif E[i][1] == n:
                s = -sign_of[i]
            else:
                continue
            args.append('%sp%d' % ('' if s > 0 else '-', line_of[i] + 1))
        q = sp.expand(inj[n])
        if q != 0:
            args.append('Q' if q == P else '-Q')
            assert q in (P, -P)
        vxs.append('vx(%s)' % ','.join(args))
    # k1, k2 in terms of line momenta
    ksub = {}
    for kk in (k1, k2):
        for j, m in mline.items():
            if sp.expand(m - kk) == 0:
                ksub[kk] = (1, 'p%d' % (j + 1))
                break
            if sp.expand(m + kk) == 0:
                ksub[kk] = (-1, 'p%d' % (j + 1))
                break
    den = {i: line_of[i] + 1 for i in ie}
    return dict(vx='*'.join(vxs), ksub=ksub, den=den, nlines=len(classes))


# ------------------------------------------------------------------ FORM program
PROJ = {'V': {'P1': '(1/i_)*(1/4)*g_(1,muprj)*%s', 'P2': '(1/i_)*(-1/4)*g_(1,PE)*PE(muext)'},
        'S': {'P1': '(i_/4)*g_(1,PE)'},
        'G': {'P1': 'i_'}}


def projector(mode, pn, bm):
    s = PROJ[mode][pn]
    if '%s' in s:
        s = s % ('PB(muprj,muext)' if bm else 'd_(muprj,muext)')
    return s


def ep_series(expr, order=4):
    """series in ep of a rational function of d at d = 4 - 2 ep (exact power-series division)"""
    e = sp.Symbol('ep')
    dd = sp.Symbol('d')
    num, den = sp.fraction(sp.cancel(sp.sympify(expr)))
    nc = sp.Poly(sp.expand(num.subs(dd, 4 - 2 * e)), e).all_coeffs()[::-1]
    dc = sp.Poly(sp.expand(den.subs(dd, 4 - 2 * e)), e).all_coeffs()[::-1]
    nc = [sp.Rational(x) for x in nc] + [0] * (order + 1)
    dc = [sp.Rational(x) for x in dc] + [0] * (order + 1)
    assert dc[0] != 0
    inv = [1 / dc[0]]
    for n in range(1, order + 1):
        inv.append(-sum(dc[j] * inv[n - j] for j in range(1, n + 1)) / dc[0])
    return sp.Add(*[sum(nc[j] * inv[n - j] for j in range(n + 1)) * e ** n for n in range(order + 1)])


def hat_include(tab, path, order=4):
    G11, G12, G22 = sp.symbols('G11 G12 G22')
    lines = []
    for (a, b, c), poly in sorted(tab.items()):
        if (a, b, c) == (0, 0, 0):
            continue
        tot = 0
        for (al, be, ga), cf in poly.items():
            tot += ep_series(cf, order) * G11 ** al * G12 ** be * G22 ** ga
        lines.append('id HMF(%d,%d,%d) = %s;' % (a, b, c, str(sp.expand(tot)).replace('**', '^')))
    lines.append('id HMF(0,0,0) = 1;')
    open(path, 'w').write('\n'.join(lines) + '\n')


def program(amps, names, scheme, outfile):
    bm = scheme == 'B'
    body = []
    allidx = set()
    m4 = set()
    for (A, mode, pn), nm in zip(amps, names):
        F = A.forcer
        terms = []
        for col, lor in A.terms:
            terms.append('(%s)*(%s)' % (col, lor))
        s = '%s*%s*%s*(%s)' % (projector(mode, pn, bm), A.line, A.pref, '+'.join(terms))
        allidx |= set(re.findall(r'\bjx\d+\b', s))
        m4 |= set(re.findall(r'\bmb\d+\b', s))
        # tag the expression with its topology data via a function to substitute later
        body.append((nm, s, F, A.loops))
    L = [HDR.rstrip(), '#include- forcer.h',
         'S xi,epi,cC2,cCA,C2,CA,dd,E11,E12,E22,E1Q,E2Q,h11,h12,h22,G11,G12,G22;',
         'S ' + ','.join('DE%d' % i for i in range(40)) + ';',
         'V K1,K2,PE,K1B,K2B;', 'CF PB,HMF;', 'S na,nb,nc;', 'I w1,w2,w3;',
         'I muext=dd' + ''.join(',%s=dd' % x for x in sorted(allidx)) + ';',
         'I muprj=%s' % ('4' if bm else 'dd') + ''.join(',%s=4' % x for x in sorted(m4)) + ';']
    for nm, s, F, lp in body:
        L.append('L %s = %s;' % (nm, s))
    if bm:
        L.append('repeat id PB(w1?,w3?)*PB(w2?,w3?) = d_(w1,w2);')
        L.append('id PB(w1?,K1) = K1B(w1);\nid PB(w1?,K2) = K2B(w1);\nid PB(w1?,PE) = PE(w1);')
        L.append('.sort\n#$bad = 0;\nif (count(PB,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVERPB\n#terminate\n#endif')
        L.append('trace4,1;')
    else:
        L.append('tracen,1;')
    L.append('.sort')
    L.append('id K1B.K1B = -(E11-h11);\nid K1B.K2B = -(E12-h12);\nid K2B.K2B = -(E22-h22);\nid K1B.PE = -E1Q;\nid K2B.PE = -E2Q;')
    L.append('id K1.K1 = -E11;\nid K1.K2 = -E12;\nid K2.K2 = -E22;\nid K1.PE = -E1Q;\nid K2.PE = -E2Q;\nid PE.PE = -1;')
    L.append('.sort\n#$bad = 0;\nif (count(K1,1,K2,1,K1B,1,K2B,1,PE,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVERVEC\n#terminate\n#endif')
    L.append('Multiply HMF(0,0,0);\nrepeat;\nid h11*HMF(na?,nb?,nc?) = HMF(na+1,nb,nc);\nid h12*HMF(na?,nb?,nc?) = HMF(na,nb+1,nc);\n'
             'id h22*HMF(na?,nb?,nc?) = HMF(na,nb,nc+1);\nendrepeat;')
    L.append('#include- hat.h')
    L.append('id G11 = E11-E1Q^2;\nid G12 = E12-E1Q*E2Q;\nid G22 = E22-E2Q^2;\nid dd = 4-2*ep;')
    L.append('.sort\n#$bad = 0;\nif (match(HMF(?a))) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVERHMF\n#terminate\n#endif')
    # per-expression topology substitution
    for nm, s, F, lp in body:
        ks = F['ksub']
        s1, k1s = ks[k1]
        sub = ['id E11 = %s.%s;' % (k1s, k1s), 'id E1Q = (%d)*%s.Q;' % (s1, k1s)]
        if k2 in ks:
            s2, k2s = ks[k2]
            sub += ['id E12 = (%d)*%s.%s;' % (s1 * s2, k1s, k2s), 'id E22 = %s.%s;' % (k2s, k2s),
                    'id E2Q = (%d)*%s.Q;' % (s2, k2s)]
        for i, j in F['den'].items():
            sub.append('id DE%d = -1/p%d.p%d;' % (i, j, j))
        nmF = nm
        L.append('Skip;\nNSkip %s;\n%s\nMultiply %s;\n.sort' % (nmF, '\n'.join(sub), F['vx']))
    L.append('#$bad = 0;\nif (count(E11,1,E12,1,E22,1,E1Q,1,E2Q,1,h11,1,h12,1,h22,1)) $bad = 1;\n')
    L.append('.sort\n#if `$bad\' != 0\n#message LEFTOVERSYM\n#terminate\n#endif')
    L.append('#call Forcer(msbarexpand=4,keepzeta2)\nB ep;\n.sort\nFormat nospaces;\nFormat 250;')
    for nm, s, F, lp in body:
        L.append('#write <%s> "%s=%%E;", %s' % (outfile, nm, nm))
    L.append('.end')
    return '\n'.join(L) + '\n'


def run(prog, tag):
    os.makedirs(FW, exist_ok=True)
    fn = os.path.join(FW, tag + '.frm')
    out = os.path.join(FW, tag + '.res')
    if os.path.exists(out) and os.path.exists(fn) and open(fn).read() == prog and os.path.exists(out + '.ok'):
        return open(out).read()
    open(fn, 'w').write(prog)
    if os.path.exists(out):
        os.remove(out)
    r = subprocess.run([FORM, '-q', '-p', FORCER + ':' + FW, tag + '.frm'], cwd=FW, capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS='1'))
    open(os.path.join(FW, tag + '.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode != 0 or not os.path.exists(out):
        raise RuntimeError('FORM failed %s: %s' % (tag, (r.stdout + r.stderr)[-2500:]))
    open(out + '.ok', 'w').write('ok')
    return open(out).read()


def parse(txt):
    loc = {s: sp.Symbol(s) for s in ('ep', 'xi', 'z2', 'z3', 'z4', 'z5', 'epi', 'cC2', 'cCA', 'C2', 'CA')}
    out = {}
    for st in txt.replace('\n', '').replace(' ', '').split(';'):
        if not st:
            continue
        nm, ex = st.split('=', 1)
        out[nm] = sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=loc)
    return out
