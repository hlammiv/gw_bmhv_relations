"""refL9 (referee of GG4/L9): independent generator.

Method (different from the worker's): every two-loop S2 contribution to the ALL-HAT blocks of
rho G c and GGG comes from one-loop Yang-Mills graphs whose internal gluon lines carry the
renormalised one-loop S2 self-energy Pi_R (fermion bubble + BM's singular, evanescent and finite
S2 GG counterterms).  Reason: the fermion-gauge vertex is barred, so an external hatted index can
never sit on the fermion loop; with 3 external hatted gluons (or rho-hat, G-hat) the fermion loop
is a two-point insertion (topological count in the report).  The bubble is integrated in closed
form, Pi^{mu nu}(k) exact in khat; the outer loop is reduced EXACTLY in phat (red.py), so there
is no eta expansion and no hat-moment expansion.

Feynman rules (Peskin conventions, D = d - i g T G): gluon prop i P/D, P = g + (1-xi) k k / D,
D = -k^2; ghost prop -i/D; 3g vertex g f^{abc}[g^{mu nu}(k1-k2)^rho + cyc] (incoming); 4g vertex
-i g^2 [...]; ghost vertex -g f^{abc} p_out^mu (a = outgoing ghost, b gluon, c incoming ghost);
rho vertex i g f^{abc} g^{alpha mu} (from rho^mu D_mu c, D_mu c^a = d c^a + g f^{abc} G^b c^c).
Fermion vertex i g gbar^mu T^a P_R; bubble:
  Pi^{mu nu}(k) = a S2 { Lfac(ep) D^{-ep} [t1 (kb kb - kb^2 gbar) + t2 kb^2 gbar + t3 kh^2 gbar] + ct }
  Lfac = -2 Ghat/(d-1), Ghat = e^{gamma ep} G(1,1);  t1 = -(d-2)/2, t2 = -(d-4)/4, t3 = 1/2
  (derived by hand: tr[gb^mu qb gb^nu (qb+kb)] with bar projection of the full tensor bubble).
  BM counterterms as 2-point vertices (i x dK):  sct = -pole:  -2/(3ep) (kb kb - kb^2 gbar) + 1/(3ep) kh^2 gbar
  fct (BM eq. FiniteCT1Loop, S2/6 (5 S_GG - int G d^2 G)):  5/6 (kb kb - kb^2 gbar) + 1/3 kb^2 gbar.
Dressed line: i P/D  ->  (iP/D)(i Pi_R)(iP/D) = -i P Pi_R P / D^2.
"""
import os, sys, itertools, subprocess
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')

# ---------------- colour (explicit SU(3)) ----------------

def su_f(N):
    # generators: generalized Gell-Mann, normalized tr(T^a T^b) = delta/2
    mats = []
    for i in range(N):
        for j in range(i + 1, N):
            A = np.zeros((N, N), complex); A[i, j] = A[j, i] = 0.5; mats.append(A)
            B = np.zeros((N, N), complex); B[i, j] = -0.5j; B[j, i] = 0.5j; mats.append(B)
    for k in range(1, N):
        C = np.zeros((N, N), complex)
        for i in range(k):
            C[i, i] = 1
        C[k, k] = -k
        C *= 1/np.sqrt(2*k*(k + 1))
        mats.append(C)
    T = np.array(mats)
    na = len(mats)
    f = np.zeros((na, na, na))
    for a in range(na):
        for b in range(na):
            comm = T[a] @ T[b] - T[b] @ T[a]
            for c in range(na):
                f[a, b, c] = np.real(-2j*np.trace(comm @ T[c]))
    return f


def colour_ratio(spec, extra=None):
    """einsum spec with f's -> rational lambda with result = lambda * C_A * f^{abc}; checked at N=2,3."""
    vals = []
    for N in (2, 3):
        f = su_f(N)
        ops = [f]*(spec.count(',') + 1)
        C = np.einsum(spec, *ops)
        # project on f^{abc}
        lam = np.einsum('abc,abc->', C, f)/np.einsum('abc,abc->', f, f)
        assert np.allclose(C, lam*f, atol=1e-10), spec
        vals.append(lam/N)
    assert abs(vals[0] - vals[1]) < 1e-10, (spec, vals)
    return Fraction(vals[0]).limit_denominator(1000)

# ---------------- Lorentz building blocks (FORM strings) ----------------

def mom(k, i, part='f'):
    """k = (cq, cp): momentum cq*q + cp*p; index i; part f(ull), b(ar), h(at)."""
    cq, cp = k
    vs = []
    for (c, v) in ((cq, 'q'), (cp, 'p')):
        if c == 0:
            continue
        if part == 'f':
            vs.append('%+d*%s(%s)' % (c, v, i))
            continue
        vs.append('%+d*%s%s(%s)' % (c, v, part, i))
    return '(' + ''.join(vs) + ')' if vs else '0'


def dotb(k1, k2, part):
    (a1, b1), (a2, b2) = k1, k2
    s = part
    return '(%d*q%s.q%s+%d*q%s.p%s+%d*p%s.p%s)' % (a1*a2, s, s, a1*b2 + b1*a2, s, s, b1*b2, s, s)


def add(k1, k2):
    return (k1[0] + k2[0], k1[1] + k2[1])


def neg(k):
    return (-k[0], -k[1])


def V3(i1, i2, i3, k1, k2, k3):
    return ('(d_(%s,%s)*(%s-%s)+d_(%s,%s)*(%s-%s)+d_(%s,%s)*(%s-%s))'
            % (i1, i2, mom(k1, i3), mom(k2, i3), i2, i3, mom(k2, i1), mom(k3, i1),
               i3, i1, mom(k3, i2), mom(k1, i2)))


def invD(k):
    if k in ((1, 0), (-1, 0)):
        return 'iD1', 'a'
    if k in ((1, -1), (-1, 1)):
        return 'iD2', 'b'
    raise ValueError(k)


def Pnum(i, j, k):
    iD, _ = invD(k)
    return '(d_(%s,%s)+(1-xi)*%s*%s*%s)' % (i, j, mom(k, i), mom(k, j), iD)


def Tpi(i, j, k):
    kbb = dotb(k, k, 'b')
    khh = dotb(k, k, 'h')
    gbar = '(d_(%s,%s)-gh(%s,%s))' % (i, j, i, j)
    return ('(X1*(%s*%s-%s*%s)+X2*%s*%s+X3*%s*%s)'
            % (mom(k, i, 'b'), mom(k, j, 'b'), kbb, gbar, kbb, gbar, khh, gbar))


class Ctr:
    n = 0

    @classmethod
    def idx(cls):
        cls.n += 1
        return 'z%d' % cls.n


def gluon_line(i, j, k, dressed):
    """returns (FORM string, constant)"""
    iD, _ = invD(k)
    if not dressed:
        return '%s*%s' % (Pnum(i, j, k), iD), 1j
    u, v = Ctr.idx(), Ctr.idx()
    return '%s*%s*%s*%s^2' % (Pnum(i, u, k), Tpi(u, v, k), Pnum(v, j, k), iD), -1j

# ---------------- graphs ----------------
# each graph: dict(name, colour spec(s), vertex strings, const, lines=[(i,j,k)], ghostprops=[k], sym)
q, p, z = (1, 0), (0, 1), (0, 0)
qmp = (1, -1)
pmq = (-1, 1)


def graphs_rgc():
    G = []
    # topology A: c(p) -> V1 [emits gluon q, index b1] -> ghost p-q -> V2 [ext gluon nu, 0] -> ghost p-q -> Vrho [gluon b2]
    G.append(dict(name='RA', col=[('efc,hbe,afh->abc', 1)],
                  verts=['%s' % mom(pmq, 'b1'), '%s' % mom(pmq, 'nu'), 'd_(al,b2)'],
                  vconst=(-1)*(-1)*(1j), lines=[('b1', 'b2', q)], ghosts=[pmq, pmq], ghostloops=0, sym=1))
    # topology B: c(p) -> V1 [gluon g1 b1, q out] -> ghost p-q -> Vrho [gluon g2 c2, q in]; V3(g1 end b3 in q, ext nu 0, g2 end c1 in -q)
    G.append(dict(name='RB', col=[('efc,ahe,fbh->abc', 1)],
                  verts=['%s' % mom(pmq, 'b1'), 'd_(al,c2)', V3('b3', 'nu', 'c1', q, z, neg(q))],
                  vconst=(-1)*(1j)*1, lines=[('b1', 'b3', q), ('c1', 'c2', q)], ghosts=[pmq], ghostloops=0, sym=1))
    return G


def graphs_rgk2():
    """second kinematics rho(p) G(p) c(0)."""
    G = []
    # A: c(0) -> V1 [emits gluon q (b1) towards Vrho] -> ghost -q -> V2 [ext gluon nu, p in] -> ghost p-q -> Vrho [gluon b2]
    G.append(dict(name='R2A', col=[('efc,hbe,afh->abc', 1)],
                  verts=['%s' % mom(neg(q), 'b1'), '%s' % mom(pmq, 'nu'), 'd_(al,b2)'],
                  vconst=(-1)*(-1)*(1j), lines=[('b1', 'b2', q)], ghosts=[neg(q), pmq], ghostloops=0, sym=1))
    # B: c(0) -> V1 [gluon g1 (b1) carries q-p to V3] -> ghost p-q -> Vrho [gluon g2 (c2) carries q from V3]
    G.append(dict(name='R2B', col=[('efc,ahe,fbh->abc', 1)],
                  verts=['%s' % mom(pmq, 'b1'), 'd_(al,c2)', V3('b3', 'nu', 'c1', qmp, p, neg(q))],
                  vconst=(-1)*(1j)*1, lines=[('b1', 'b3', qmp), ('c1', 'c2', q)], ghosts=[pmq], ghostloops=0, sym=1))
    return G


def graphs_ggg():
    G = []
    # gluon triangle: L12 q (V1->V2), L23 q-p (V2->V3), L31 q-p (V3->V1)
    G.append(dict(name='TRI', col=[('ayx,byz,czx->abc', 1)],
                  verts=[V3('mu', 'b1', 'a1', p, neg(q), qmp), V3('nu', 'b2', 'c1', neg(p), q, neg(qmp)),
                         V3('rho', 'c2', 'a2', z, qmp, neg(qmp))],
                  vconst=1, lines=[('b1', 'b2', q), ('c1', 'c2', qmp), ('a1', 'a2', qmp)], ghosts=[], ghostloops=0, sym=1))
    # bubble (ii): ext a on 3-vertex; x line q (V->W), y line p-q
    W = lambda e1, e2, x2, y2: [  # 4-vertex legs (b,e1),(c,e2),(x,x2),(y,y2): (colour spec part, lorentz)
        ('bce,xye', 'd_(%s,%s)*d_(%s,%s)-d_(%s,%s)*d_(%s,%s)' % (e1, x2, e2, y2, e1, y2, e2, x2)),
        ('bxe,cye', 'd_(%s,%s)*d_(%s,%s)-d_(%s,%s)*d_(%s,%s)' % (e1, e2, x2, y2, e1, y2, e2, x2)),
        ('bye,cxe', 'd_(%s,%s)*d_(%s,%s)-d_(%s,%s)*d_(%s,%s)' % (e1, e2, x2, y2, e1, x2, e2, y2))]
    w = W('nu', 'rho', 'a2', 'b2')
    G.append(dict(name='BUB2', col=[('axy,' + c + '->abc', l) for (c, l) in w],
                  verts=[V3('mu', 'a1', 'b1', p, neg(q), neg(pmq)), 'W4'],
                  vconst=1*(-1j), lines=[('a1', 'a2', q), ('b1', 'b2', pmq)], ghosts=[], ghostloops=0, sym=0.5))
    w = W('mu', 'rho', 'a2', 'b2')
    w = [(c.replace('b', 'a', 1) if c.startswith('b') else c, l) for (c, l) in w]
    G.append(dict(name='BUB3', col=[('bxy,' + c + '->abc', l) for (c, l) in w],
                  verts=[V3('nu', 'a1', 'b1', neg(p), q, neg(qmp)), 'W4'],
                  vconst=1*(-1j), lines=[('a1', 'a2', q), ('b1', 'b2', qmp)], ghosts=[], ghostloops=0, sym=0.5))
    # ghost triangles (undressed only; for the pure-YM check)
    G.append(dict(name='GH1', col=[('yax,zby,xcz->abc', 1)],
                  verts=['%s' % mom(q, 'mu'), '%s' % mom(qmp, 'nu'), '%s' % mom(qmp, 'rho')],
                  vconst=-1, lines=[], ghosts=[q, qmp, qmp], ghostloops=1, sym=1))
    G.append(dict(name='GH2', col=[('yax,zcy,xbz->abc', 1)],
                  verts=['%s' % mom(q, 'mu'), '%s' % mom(q, 'rho'), '%s' % mom(qmp, 'nu')],
                  vconst=-1, lines=[], ghosts=[q, q, qmp], ghostloops=1, sym=1))
    return G


PROJ = {
    'rgc': {'Pg': 'gh(al,nu)', 'Ppp': 'ph(al)*ph(nu)',
            'Pgb': '(d_(al,nu)-gh(al,nu))', 'Pbb': 'pb(al)*pb(nu)'},
    'ggg': {'P1': 'gh(mu,nu)*ph(rho)', 'P2': 'gh(mu,rho)*ph(nu)', 'P3': 'gh(nu,rho)*ph(mu)',
            'P4': 'ph(mu)*ph(nu)*ph(rho)'},
}
PROJ['rgk'] = PROJ['rgc']
TREE_CONST = {'rgc': 1j, 'ggg': 1}


def build(g, dress, proj):
    """FORM expression for graph g with line index `dress` dressed (None: undressed)."""
    Ctr.n = 0
    parts = []
    const = g['vconst'] * g['sym'] * (1j) * ((-1) ** g['ghostloops'])
    for k in g['ghosts']:
        iD, _ = invD(k)
        parts.append(iD)
        const *= -1j
    for li, (i, j, k) in enumerate(g['lines']):
        s, c = gluon_line(i, j, k, li == dress)
        parts.append(s)
        const *= c
    cols = [(colour_ratio(spec), lor) for (spec, lor) in g['col']]
    verts = []
    for v in g['verts']:
        if v == 'W4':
            verts.append('(' + '+'.join('(%d/%d)*(%s)' % (c.numerator, c.denominator, lor) for (c, lor) in cols) + ')')
        else:
            verts.append(v)
    colfac = Fraction(1) if any(v == 'W4' for v in g['verts']) else cols[0][0]
    const = const / TREE_CONST['rgc' if g['name'].startswith('R') else 'ggg']
    expr = ' |*| '.join([proj] + verts + parts)
    return expr, const, colfac


HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()


def form_program(expr, outfile):
    facs = expr.split(' |*| ')
    body = 'Local E = %s;\n.sort\n#call contr\n' % facs[0]
    for f in facs[1:]:
        body += 'multiply %s;\n.sort\n#call contr\n' % f
    return HDR + r"""
Off statistics;
Symbols d, xi, X1, X2, X3, iD1, iD2, QQ, QP, QBB, QHH, QBPB, QHPH, PBB, PHH;
Dimension d;
Vectors q, p, qb, qh, pb, ph, v1;
Indices al, nu, mu, rho, a1, a2, b1, b2, b3, c1, c2, z1, z2, z3, z4, z5, z6, z7, z8, w1, w2, w3;
Tensors gh;
#procedure contr
repeat;
  id gh(w1?,w2?)*gh(w2?,w3?) = gh(w1,w3);
  id gh(w1?,w2?)*gh(w3?,w2?) = gh(w1,w3);
  id gh(w2?,w1?)*gh(w2?,w3?) = gh(w1,w3);
  id gh(w2?,w1?)*gh(w3?,w2?) = gh(w1,w3);
  id gh(w1?,w1?) = d-4;
  id gh(qb,w1?) = 0;
  id gh(w1?,qb) = 0;
  id gh(pb,w1?) = 0;
  id gh(w1?,pb) = 0;
  id gh(qb,v1?) = 0;
  id gh(v1?,qb) = 0;
  id gh(pb,v1?) = 0;
  id gh(v1?,pb) = 0;
  id gh(q,w1?) = qh(w1);
  id gh(w1?,q) = qh(w1);
  id gh(p,w1?) = ph(w1);
  id gh(w1?,p) = ph(w1);
  id gh(q,v1?) = qh.v1;
  id gh(v1?,q) = qh.v1;
  id gh(p,v1?) = ph.v1;
  id gh(v1?,p) = ph.v1;
  id gh(qh,v1?) = qh.v1;
  id gh(v1?,qh) = qh.v1;
  id gh(ph,v1?) = ph.v1;
  id gh(v1?,ph) = ph.v1;
  id gh(qh,w1?) = qh(w1);
  id gh(w1?,qh) = qh(w1);
  id gh(ph,w1?) = ph(w1);
  id gh(w1?,ph) = ph(w1);
  id qb.qh = 0;
  id qb.ph = 0;
  id pb.qh = 0;
  id pb.ph = 0;
  id q.qh = qh.qh;
  id q.qb = qb.qb;
  id q.ph = qh.ph;
  id q.pb = qb.pb;
  id p.qh = qh.ph;
  id p.qb = qb.pb;
  id p.ph = ph.ph;
  id p.pb = pb.pb;
endrepeat;
#endprocedure
""" + body + r"""id q.q = QQ;
id q.p = QP;
id p.p = PBB + PHH;
id qb.qb = QBB;
id qh.qh = QHH;
id qb.pb = QBPB;
id qh.ph = QHPH;
id pb.pb = PBB;
id ph.ph = PHH;
.sort
#write <%s> "%%E", E
.end
""" % outfile


def run_form(tag, expr):
    frm = os.path.join(FW, tag + '.frm')
    out = os.path.join(FW, tag + '.res')
    if os.path.exists(out) and os.path.getsize(out) > 0:
        src = open(frm).read() if os.path.exists(frm) else ''
        if src == form_program(expr, out):
            return open(out).read()
    if os.path.exists(out):
        os.remove(out)
    open(frm, 'w').write(form_program(expr, out))
    r = subprocess.run([FORM, '-q', '-w1', frm], cwd=FW, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(out):
        raise RuntimeError(r.stdout[-3000:] + r.stderr[-2000:])
    return open(out).read()
