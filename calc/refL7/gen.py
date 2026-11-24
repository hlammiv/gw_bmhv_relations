# refL7: independent referee code for J9b (two-loop BMHV fermion functions at phat != 0, O(eta)).
# Own Feynman rules (Euclidean), own graph list (abelian chiral QED + S2 insertions in ghost and Rbar c psi),
# own hat averaging (wg.py, Weingarten), own projectors.  Uses only FORM + Forcer.  No worker imports.
#
# Conventions (Euclidean, e^{-S}):  S = psibar (dslash - i e Abar-slash P_R) psi + 1/4 F^2 + 1/(2 xi)(dA)^2
#   fermion propagator S(q) = -i qslash/q^2 (only qbar-slash survives between P_L ... P_R), vertex  i gamma_bar,
#   photon propagator D(k) = [delta - (1-xi) k k/k^2]/k^2, closed loop (-1), P_R in loops -> 1/2 tr4.
#   Ratios to tree: self energy F = G/(-i pbar-slash), vertex A,B: G^mu = i(A gbar^mu + B pbar^mu pbar-slash).
#   Counterterms enter as vertices -delta^n(dS).  Loop measure: Forcer msbar (one factor a = e^2/16pi^2 per loop).
import sys, os, re, itertools, subprocess, pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp

FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
HDR = os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')
FW = os.path.join(HERE, 'fw')

# ---------------------------------------------------------------- momenta
def add(a, b, s=1):
    return tuple(x + s*y for x, y in zip(a, b))
K1 = (1, 0, 0); K2 = (0, 1, 0); QQ = (0, 0, 1); ZERO = (0, 0, 0)
def norm(m):
    for x in m:
        if x != 0:
            return m if x > 0 else tuple(-y for y in m)
    return m
def lin(m, names):
    t = []
    for c, n in zip(m, names):
        if c == 0: continue
        t.append('%+d*%s' % (c, n))
    return '(' + ''.join(t) + ')' if t else '0'
def bar(m):   return lin(m, ['kb1', 'kb2', 'pb'])
def full(m):  return lin(m, ['kk1', 'kk2', 'Q'])
def barc(m, i):  # component
    return lin(m, ['kb1(%s)' % i, 'kb2(%s)' % i, 'pb(%s)' % i])
def slash(m, line=1):
    t = []
    for c, n in zip(m, ['kb1', 'kb2', 'pb']):
        if c: t.append('%+d*g_(%d,%s)' % (c, line, n))
    return '(' + ''.join(t) + ')'
def dotb(a, b):
    t = []
    for c1, n1 in zip(a, ['kb1', 'kb2', 'pb']):
        for c2, n2 in zip(b, ['kb1', 'kb2', 'pb']):
            if c1*c2: t.append('%+d*%s.%s' % (c1*c2, n1, n2))
    return '(' + ''.join(t) + ')' if t else '0'
def dotf(a, b):
    t = []
    for c1, n1 in zip(a, ['kk1', 'kk2', 'Q']):
        for c2, n2 in zip(b, ['kk1', 'kk2', 'Q']):
            if c1*c2: t.append('%+d*%s.%s' % (c1*c2, n1, n2))
    return '(' + ''.join(t) + ')' if t else '0'
def den(m):
    m = norm(m); return 'den(%d,%d,%d)' % m

class Ctx:
    def __init__(self):
        self.n = 0
    def idx(self):
        self.n += 1; return 'my%d' % self.n

def Dbar(i, j, k):
    return '(d_(%s,%s)-(1-xi)*%s*%s*%s)*%s' % (i, j, barc(k, i), barc(k, j), den(k), den(k))

def dS(a, b, k, cT):
    """photon/gluon one-loop S2 counterterm (as it appears in Gamma): sing + fin.
       sing = iep*[ 2/3 (kb kb - kb^2 g) - 1/3 khat^2 g ]  ; fin = -1/3 kb^2 g + cT (kb^2 g - kb kb)."""
    kb2 = dotb(k, k); kh2 = '(%s-%s)' % (dotf(k, k), kb2)
    ka, kbb = barc(k, a), barc(k, b)
    sing = 'iep*(2/3*(%s*%s-%s*d_(%s,%s)) - 1/3*%s*d_(%s,%s))' % (ka, kbb, kb2, a, b, kh2, a, b)
    if os.environ.get('REFL7_NO_EVAN'):
        sing = 'iep*(2/3*(%s*%s-%s*d_(%s,%s)))' % (ka, kbb, kb2, a, b)
    fin = '(-1/3*%s*d_(%s,%s) + (%s)*(%s*d_(%s,%s)-%s*%s))' % (kb2, a, b, cT, kb2, a, b, ka, kbb)
    return '(%s+%s)' % (sing, fin)

def photon(ph, ctx, cT, sw):
    """ph = (kind, i, j, k).  kind D, VP (explicit fermion loop, loop momentum k2), CT"""
    kind, i, j, k = ph
    if kind == 'D':
        return Dbar(i, j, k)
    a1, a2 = ctx.idx(), ctx.idx()
    if kind == 'VP':
        l = K2; lk = add(K2, k, -1)
        loop = '(-1)*(1/2)*(i_)^2*(-i_)^2*g_(2,%s)*%s*g_(2,%s)*%s*%s*%s' % (a2, slash(l, 2), a1, slash(lk, 2), den(l), den(lk))
        return '%s*%s*%s' % (Dbar(i, a1, k), loop, Dbar(a2, j, k))
    if kind == 'CT':
        return '%s*(-1)*%s*%s' % (Dbar(i, a1, k), dS(a1, a2, k, cT), Dbar(a2, j, k))
    T = '(%s*d_(%s,%s)-%s*%s)*%s*%s' % (dotf(k, k), i, j, barc(k, i), barc(k, j), den(k), den(k))
    if kind == 'YM':   # d-dim one-loop YM gluon self energy (graph conv., units CA): -(k^2 g - k k) P(ep,xi) B(k^2), explicit inner bubble
        l = K2; lk = add(K2, k, -1)
        P = '(xi*rat(6*ep^2-11*ep+3,6-4*ep)+xi^2*rat(2*ep^2-3*ep,12-8*ep)+rat(-14*ep^2+37*ep-26,12-8*ep))'
        return '(-1)*%s*%s*%s*%s' % (P, T, den(l), den(lk))
    if kind == 'YMCT':  # -delta S, delta S = pole = (13/6 - xi/2) iep (k^2 g - k k)
        return '(-1)*(13/6-xi/2)*iep*%s' % T
    raise ValueError

def openline(elems):
    out = []
    for e in elems:
        if e[0] == 'V':
            out.append('(%s)*g_(1,%s)' % (e[2], e[1]))
        elif e[0] == 'S':
            out.append('(-i_)*%s*%s' % (slash(e[1]), den(e[1])))
        elif e[0] == 'K':
            out.append('(-i_)*(%s)*%s' % (e[2], slash(e[1])))
        elif e[0] == 'E':   # external vertex
            out.append('(%s)*g_(1,mext)' % e[1])
    return '*'.join(out)

# ---------------------------------------------------------------- graph lists (abelian + S2)
# zs, d1s: singular one-loop fermion counterterm coefficients (of iep); zf finite kinetic.
def se_graphs(cT, sw):
    """two-loop + ct graphs of the fermion self energy; returns list of (name, colour, elems, photons, loops)"""
    Z = 'zct'   # kinetic ct coefficient symbol = zs*iep + zf
    D1 = 'd1ct' # vertex ct coefficient = d1s*iep
    G = []
    # rainbow
    G.append(('rainbow', 'C2C2', [('V', 'mv4', 'i_'), ('S', add(QQ, K1, -1)), ('V', 'mv3', 'i_'), ('S', add(add(QQ, K1, -1), K2, -1)),
                                  ('V', 'mv2', 'i_'), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_')],
              [('D', 'mv1', 'mv4', K1), ('D', 'mv2', 'mv3', K2)], 2))
    G.append(('crossed', 'C2C2', [('V', 'mv4', 'i_'), ('S', add(QQ, K2, -1)), ('V', 'mv3', 'i_'), ('S', add(add(QQ, K1, -1), K2, -1)),
                                  ('V', 'mv2', 'i_'), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_')],
              [('D', 'mv1', 'mv3', K1), ('D', 'mv2', 'mv4', K2)], 2))
    G.append(('vp', 'C2S2', [('V', 'mv2', 'i_'), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_')], [('VP', 'mv1', 'mv2', K1)], 2))
    # counterterm graphs (one loop)
    G.append(('ct_kin', 'C2C2', [('V', 'mv2', 'i_'), ('S', add(QQ, K1, -1)), ('K', add(QQ, K1, -1), Z), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_')],
              [('D', 'mv1', 'mv2', K1)], 1))
    G.append(('ct_v1', 'C2C2', [('V', 'mv2', 'i_'), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_*' + D1)], [('D', 'mv1', 'mv2', K1)], 1))
    G.append(('ct_v2', 'C2C2', [('V', 'mv2', 'i_*' + D1), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_')], [('D', 'mv1', 'mv2', K1)], 1))
    G.append(('ct_ph', 'C2S2', [('V', 'mv2', 'i_'), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_')], [('CT', 'mv1', 'mv2', K1)], 1))
    return G

def se_oneloop():
    return [('one', 'C2', [('V', 'mv2', 'i_'), ('S', add(QQ, K1, -1)), ('V', 'mv1', 'i_')], [('D', 'mv1', 'mv2', K1)], 1)]

def insert(graph, kin):
    """insert the external photon (index mext) on each internal open-line propagator.
       kin 1: zero photon momentum; kin 2: photon brings Q, incoming fermion has 0."""
    name, col, elems, phs, loops = graph
    out = []
    pos = [n for n, e in enumerate(elems) if e[0] == 'S']
    for n in pos:
        q = elems[n][1]
        new = []
        for m, e in enumerate(elems):
            if m < n:
                new.append(e)
            elif m == n:
                if kin == 1:
                    new += [('S', q), ('E', 'i_'), ('S', q)]
                else:
                    new += [('S', q), ('E', 'i_'), ('S', add(q, QQ, -1))]
            else:
                if kin == 2 and e[0] in ('S', 'K'):
                    e = (e[0], add(e[1], QQ, -1)) + tuple(e[2:])
                new.append(e)
        out.append(('%s_ins%d' % (name, n), col, new, phs, loops))
    return out

def vertex_graphs(kin, cT, sw):
    G = []
    for g in se_graphs(cT, sw):
        G += insert(g, kin)
    # external vertex replaced by its ct (one loop)
    for g in insert(se_oneloop()[0], kin):
        name, col, elems, phs, loops = g
        elems = [('E', 'i_*d1ct') if e[0] == 'E' else e for e in elems]
        G.append(('ct_ext_' + name, 'C2C2', elems, phs, loops))
    return G

def vertex_oneloop(kin):
    return insert(se_oneloop()[0], kin)

# ---------------------------------------------------------------- FORM program
DECL = r'''
#include- forcer.h
S n1,n2,n3,n4,n5;
S xi, eta, HH11, HH12, HH22, PP1, PP2, iep, zct, d1ct, zs, zf, d1s, al1, al2, GG11, GG12, GG22;
V kk1, kk2, kb1, kb2, pb;
CF den, hm;
I my9=4, mext=4, mv1=4, mv2=4, mv3=4, mv4=4, my1=4, my2=4, my3=4, my4=4, my5=4, my6=4, my7=4, my8=4;
'''

def integrand(graph, proj, cT, sw, extra=''):
    name, col, elems, phs, loops = graph
    ctx = Ctx()
    fac = [openline(elems)] + [photon(p, ctx, cT, sw) for p in phs]
    return '*'.join(fac)

PROJ = {
    'SE': 'i_*g_(1,pb)/4*(1+eta)',          # F = i tr[pbslash G]/(4(1-eta))
    'V1': 'g_(1,mext)/4',                   # P1 = tr[gbar_mu G^mu]/4
    'V2': 'g_(1,pb)*pb(mext)/4',            # P2 = tr[pbslash pbar_mu G^mu]/4
}

def kite_map(dens, loops):
    """find k1,k2 -> (a,b,Q) map such that all den momenta are kite lines.  kite: p1=a, p2=Q-a, p3=b, p4=Q-b, p5=a-b."""
    if loops == 1:
        lines = {norm((1, 0, 0)): 'p1', norm((-1, 0, 1)): 'p2'}
        for x in (1, -1):
            for z in (-1, 0, 1):
                m1 = (x, 0, z); ok = True; mp = {}
                for d in dens:
                    v = norm(tuple(d[0]*m1[i] + d[2]*(1 if i == 2 else 0) for i in range(3)))
                    if v not in lines: ok = False; break
                    mp[d] = lines[v]
                if ok: return (m1, None), mp, 'vx(-Q,p1,p2)*vx(-p1,-p2,Q)'
        raise RuntimeError('no 1-loop map %s' % dens)
    lines = {norm((1, 0, 0)): 'p1', norm((-1, 0, 1)): 'p2', norm((0, 1, 0)): 'p3', norm((0, -1, 1)): 'p4', norm((1, -1, 0)): 'p5'}
    R = (-1, 0, 1)
    for m1 in itertools.product(R, R, R):
        for m2 in itertools.product(R, R, R):
            if m1[0]*m2[1] - m1[1]*m2[0] == 0: continue
            ok = True; mp = {}
            for d in dens:
                v = tuple(d[0]*m1[i] + d[1]*m2[i] + (d[2] if i == 2 else 0) for i in range(3))
                v = norm(v)
                if v not in lines: ok = False; break
                mp[d] = lines[v]
            if ok:
                return (m1, m2), mp, 'vx(-Q,p1,p2)*vx(-p1,p3,p5)*vx(-p2,-p5,p4)*vx(-p3,-p4,Q)'
    raise RuntimeError('no kite map for %s' % (dens,))

def dens_of(expr):
    return sorted(set(tuple(int(x) for x in m) for m in re.findall(r'den\((-?\d+),(-?\d+),(-?\d+)\)', expr)))

def run_form(src, tag):
    fn = os.path.join(FW, tag + '.frm')
    with open(fn, 'w') as f:
        f.write(open(HDR).read()); f.write(src)
    r = subprocess.run([FORM, '-p', FORCER, '-q', tag + '.frm'], cwd=FW, capture_output=True, text=True, timeout=3000)
    if r.returncode != 0:
        raise RuntimeError('FORM failed %s\n%s' % (tag, r.stdout[-3000:] + r.stderr[-2000:]))
    return r.stdout

def pass1(expr, proj):
    return DECL + r'''
L F = %s*%s;
trace4,2;
trace4,1;
.sort
''' % (proj, expr) + HATSUB + r'''
B hm;
.sort
Print[] F;
.end
'''

HATSUB = r'''
id kb1.kb1 = kk1.kk1 - HH11;
id kb1.kb2 = kk1.kk2 - HH12;
id kb2.kb2 = kk2.kk2 - HH22;
id kb1.pb = kk1.Q - PP1;
id kb2.pb = kk2.Q - PP2;
id pb.pb = 1 - eta;
if (count(eta,2,PP1,1,PP2,1) > 2) discard;
.sort
multiply hm(0,0,0,0,0);
repeat id HH11*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1+1,n2,n3,n4,n5);
repeat id HH12*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2+1,n3,n4,n5);
repeat id HH22*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2,n3+1,n4,n5);
repeat id PP1*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2,n3,n4+1,n5);
repeat id PP2*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2,n3,n4,n5+1);
'''

def pass2(expr, proj, table, kmap, dmap, vx, nexp):
    (m1, m2) = kmap
    def vec(m):
        t = []
        for c, n in zip(m, ['p1', 'p3', 'Q']):
            if c: t.append('%+d*%s' % (c, n))
        return '(' + ''.join(t) + ')'
    subs = 'id kk1 = %s;\n' % vec(m1)
    if m2 is not None:
        subs += 'id kk2 = %s;\n' % vec(m2)
    dsub = ''.join('id den(%d,%d,%d) = 1/%s.%s;\n' % (d + (p, p)) for d, p in dmap.items())
    return DECL + r'''
L F = %s*%s;
trace4,2;
trace4,1;
.sort
''' % (proj, expr) + HATSUB + r'''
.sort
#include %s
.sort
id al1 = kk1.Q;
id al2 = kk2.Q;
id GG11 = kk1.kk1 - kk1.Q^2;
id GG12 = kk1.kk2 - kk1.Q*kk2.Q;
id GG22 = kk2.kk2 - kk2.Q^2;
if (count(eta,1) > 1) discard;
id zct = zs*iep + zf;
id d1ct = d1s*iep;
.sort
%s%s
multiply %s;
.sort
#call Forcer(msbarexpand=%d)
.sort
id iep = ep^-1;
B eta, ep, xi, zs, zf, d1s;
.sort
Format nospaces;
Format 255;
Print +s F;
.end
''' % (table, subs, dsub, vx, nexp)

def parse(out):
    m = re.search(r'F\s*=(.*?);', out, re.S)
    s = m.group(1).replace('\n', '').replace(' ', '')
    if 'hm(' in s or 'den(' in s: raise RuntimeError('unreduced hm/den in output')
    s = s.replace('^', '**').replace('i_', 'I')
    loc = {n: sp.Symbol(n) for n in ['xi', 'eta', 'ep', 'z3', 'z4', 'z5', 'zs', 'zf', 'd1s']}
    loc['I'] = sp.I
    return sp.expand(sp.sympify(s, locals=loc))

def table_text(mons):
    import wg
    lines = []
    for mo in mons:
        e = wg.avg_monomial(*mo, order=1)
        e = sp.expand(e)
        # coefficients rational in ep -> rat(num,den)
        terms = sp.Poly(e, *[sp.Symbol(n) for n in ['al1', 'al2', 'G11', 'G12', 'G22']], wg.eta).terms()
        rhs = []
        for powers, c in terms:
            c = sp.factor(c)
            n, d = sp.fraction(sp.together(c))
            n = sp.expand(n); d = sp.expand(d)
            mon = '*'.join('%s^%d' % (v, p) for v, p in zip(['al1', 'al2', 'GG11', 'GG12', 'GG22', 'eta'], powers) if p)
            rhs.append('+rat(%s,%s)%s' % (str(n).replace('**', '^'), str(d).replace('**', '^'), ('*' + mon) if mon else ''))
        lines.append('id hm(%d,%d,%d,%d,%d) = %s;' % (mo + (''.join(rhs) if rhs else '0',)))
    return '\n'.join(lines) + '\n'

def compute(graph, projname, cT, sw, tag, nexp):
    expr = integrand(graph, PROJ[projname], cT, sw)
    dens = dens_of(expr)
    kmap, dmap, vx = kite_map(dens, graph[4])
    out1 = run_form(pass1(expr, PROJ[projname]), tag + '_p1')
    o1 = re.sub(r'\s+', '', out1)
    mons = sorted(set(tuple(int(x) for x in m) for m in re.findall(r'hm\((\d+),(\d+),(\d+),(\d+),(\d+)\)', o1)))
    tab = os.path.join(FW, tag + '_tab.h')
    with open(tab, 'w') as f:
        f.write(table_text(mons))
    out2 = run_form(pass2(expr, PROJ[projname], tab, kmap, dmap, vx, nexp), tag + '_p2')
    return parse(out2), mons

# ---------------------------------------------------------------- extra integrands (VP check, ghost, Rbar c psi)
def vp_oneloop(contr):
    """one-loop Pi^{mu nu}(Q) (graph convention) contracted with gbar (contr='g') or Qbar Qbar ('QQ')."""
    l = K1; lk = add(K1, QQ, -1)
    loop = '(-1)*(1/2)*(i_)^2*(-i_)^2*g_(2,my2)*%s*g_(2,my1)*%s*%s*%s' % (slash(l, 2), slash(lk, 2), den(l), den(lk))
    c = 'd_(my1,my2)' if contr == 'g' else 'pb(my1)*pb(my2)'
    return loop + '*' + c

def uvec(g, k, a):
    """g_mu D^{mu a}(k), a barred: [gbar^a - (1-xi)(g.k) kbar^a/k^2]/k^2"""
    return '(%s-(1-xi)*%s*%s*%s)*%s' % (barc(g, a), dotf(g, k), barc(k, a), den(k), den(k))

def ghost_graph(kind, cT):
    """ghost self energy (external Q).  kind 'one' | 'vp' | 'ct'.  returns integrand of G (graph); ratio f = -G."""
    k = K1; g = add(QQ, K1, -1)
    if kind == 'one':
        return '(%s-(1-xi)*%s*%s*%s)*%s*%s' % (dotf(QQ, g), dotf(QQ, k), dotf(k, g), den(k), den(k), den(g))
    a1, a2 = 'my1', 'my2'
    u = uvec(g, k, a1); w = uvec(QQ, k, a2)
    if kind == 'vp':
        l = K2; lk = add(K2, k, -1)
        mid = '(-1)*(1/2)*(i_)^2*(-i_)^2*g_(2,%s)*%s*g_(2,%s)*%s*%s*%s' % (a2, slash(l, 2), a1, slash(lk, 2), den(l), den(lk))
    else:
        mid = '(-1)*' + dS(a1, a2, k, cT)
    return '%s*%s*%s*%s' % (u, mid, w, den(g))

def rcpsi_graph(kin, kind, cT):
    """Rbar c psi; kin 'c(p)psi(0)' -> 'cp', 'c(0)psi(p)' -> 'psip'.  gluon k1 from ghost vertex to fermion vertex."""
    k = K1
    if kin == 'cp':
        g = add(QQ, K1, -1); qf = K1
    else:
        g = tuple(-x for x in K1); qf = add(QQ, K1)
    line = '(-i_)*%s*%s*(i_)*g_(1,my9)' % (slash(qf), den(qf))
    if kind == 'one':
        return '%s*%s*%s' % (line, uvec(g, k, 'my9'), den(g))
    a1, a2 = 'my1', 'my2'
    u = uvec(g, k, a1)
    if kind == 'vp':
        l = K2; lk = add(K2, k, -1)
        mid = '(-1)*(1/2)*(i_)^2*(-i_)^2*g_(2,%s)*%s*g_(2,%s)*%s*%s*%s' % (a2, slash(l, 2), a1, slash(lk, 2), den(l), den(lk))
    else:
        mid = '(-1)*' + dS(a1, a2, k, cT)
    return '%s*%s*%s*%s*%s' % (line, u, mid, Dbar(a2, 'my9', k), den(g))

def compute_expr(expr, proj, loops, tag, nexp=2):
    dens = dens_of(expr)
    kmap, dmap, vx = kite_map(dens, loops)
    out1 = run_form(pass1(expr, proj), tag + '_p1')
    o1 = re.sub(r'\s+', '', out1)
    mons = sorted(set(tuple(int(x) for x in m) for m in re.findall(r'hm\((\d+),(\d+),(\d+),(\d+),(\d+)\)', o1)))
    tab = os.path.join(FW, tag + '_tab.h')
    with open(tab, 'w') as f:
        f.write(table_text(mons))
    out2 = run_form(pass2(expr, proj, tab, kmap, dmap, vx, nexp), tag + '_p2')
    return parse(out2), mons

# ---------------------------------------------------------------- one-loop non-abelian vertex graph (3-gluon vertex), test of C structure
def _dot(x, y):
    """x,y: ('E',idx) barred basis | ('F',mom) full | ('H',mom) hat part"""
    if x[0] == 'E' and y[0] == 'E': return 'd_(%s,%s)' % (x[1], y[1])
    if x[0] == 'E': x, y = y, x
    if y[0] == 'E':
        return barc(x[1], y[1]) if x[0] == 'F' else '0'
    if x[0] == 'F' and y[0] == 'F': return dotf(x[1], y[1])
    return '(%s-%s)' % (dotf(x[1], y[1]), dotb(x[1], y[1]))   # hat dot

def v3(c, a, b, q, kA, kB):
    """g_{mu rho}(q-kA)_nu + g_{rho nu}(kA-kB)_mu + g_{nu mu}(kB-q)_rho contracted with c(mu), a(rho), b(nu); all momenta incoming"""
    return '(%s*%s + %s*%s + %s*%s)' % (_dot(c, a), _dot(('F', add(q, kA, -1)), b), _dot(a, b), _dot(('F', add(kA, kB, -1)), c),
                                         _dot(b, c), _dot(('F', add(kB, q, -1)), a))

def nonab_vertex(kin, proj):
    l = K1
    if kin == 1: q, pin, pout = ZERO, QQ, QQ
    else: q, pin, pout = QQ, ZERO, QQ
    kA = add(pin, l, -1); kB = add(l, pout, -1)
    c = {'P1': ('E', 'mext'), 'P2': ('F', QQ), 'P3': ('H', QQ)}[proj]
    terms = []
    for ta in ('g', 'k'):
        for tb in ('g', 'k'):
            a = ('E', 'my1') if ta == 'g' else ('F', kA)
            b = ('E', 'my2') if tb == 'g' else ('F', kB)
            f = []
            if ta == 'k': f.append('(-(1-xi))*%s*%s' % (barc(kA, 'my1'), den(kA)))
            if tb == 'k': f.append('(-(1-xi))*%s*%s' % (barc(kB, 'my2'), den(kB)))
            f.append(v3(c, a, b, q, kA, kB))
            terms.append('*'.join(f))
    line = '(i_)*g_(1,my2)*(-i_)*%s*%s*(i_)*g_(1,my1)' % (slash(l), den(l))
    return '%s*(%s)*%s*%s' % (line, '+'.join(terms), den(kA), den(kB))

def se_3g(proj_unused=None):
    """two-loop self energy graph with one 3-gluon vertex (C2 CA): outer V3 gamma, S(Q-k1), nonab vertex subgraph (loop k2,
       p_in = Q, q = -k1), outer gluon D(k1) between V3 and the 3g vertex.  normalization s = 1/2 (from the one-loop vertex)."""
    pin, q, pout = QQ, tuple(-x for x in K1), add(QQ, K1, -1)
    l = K2; kA = add(pin, l, -1); kB = add(l, pout, -1)
    terms = []
    for tc in ('g', 'k'):
        c = ('E', 'mv3') if tc == 'g' else ('F', K1)
        for ta in ('g', 'k'):
            for tb in ('g', 'k'):
                a = ('E', 'my1') if ta == 'g' else ('F', kA)
                b = ('E', 'my2') if tb == 'g' else ('F', kB)
                f = []
                if tc == 'k': f.append('(-(1-xi))*%s*%s' % (barc(K1, 'mv3'), den(K1)))
                if ta == 'k': f.append('(-(1-xi))*%s*%s' % (barc(kA, 'my1'), den(kA)))
                if tb == 'k': f.append('(-(1-xi))*%s*%s' % (barc(kB, 'my2'), den(kB)))
                f.append(v3(c, a, b, q, kA, kB))
                terms.append('*'.join(f))
    line = '(i_)*g_(1,mv3)*(-i_)*%s*%s*(i_)*g_(1,my2)*(-i_)*%s*%s*(i_)*g_(1,my1)' % (slash(pout), den(pout), slash(l), den(l))
    return '(1/2)*%s*(%s)*%s*%s*%s' % (line, '+'.join(terms), den(kA), den(kB), den(K1))
