"""refL5: independent FORM/Forcer builder for the S2 parts of the two-loop psibar G psi vertex (any kinematics with
one external momentum), the one-loop vertex, one-loop GG and GGG checks, and the two-loop gluon C2 S2 self-energy.

Nothing from the worker's code or from the refL2b / trackL2 engines is used.  Integrals: Forcer (massless
propagator IBP, FORM).  BMHV hat components: conditional moment table hatmom.h (derived in hatmom.py).

Conventions (Peskin, Minkowski; couplings g and colour stripped, put back by hand):
  fermion propagator  i f-slash / f^2         vertex i gamma^mu (BMHV: gammabar P_R; NDR gamma P_R)
  gluon propagator    -i [g - (1-xi) r r / r^2] / r^2
  three-gluon vertex  f^{abc} [g^{mu nu}(k-p)^rho + g^{nu rho}(p-q)^mu + g^{rho mu}(q-k)^nu], momenta incoming
  closed fermion loop (-1) Tr, times 1/2 from P_R (gamma5-odd parts dropped)
  each loop: integral d^dk/(2pi)^d = i/(16 pi^2) x [Euclidean integral]; with g^2/(16pi^2) = a every loop is 'i'
BMHV: every vertex touching a fermion is barred, so fermion lines and loops contain only barred momenta (the FORM
vectors k1,k2,p in gamma matrices / 4-dim index slots are the barred parts).  Full d-dim dot products occur only at
the d-dim three-gluon vertex contracted with xi-terms; they are written as barred dot + hat product hh_ab.
Denominators are full.  Signature: every Minkowski dot product (barred or hat) is minus the Euclidean one.
Line momenta are mapped on the kite family p1 = k1, p2 = Q-k1, p3 = k2, p4 = Q-k2, p5 = k1-k2 (Q = p).
"""
import os, subprocess, sys, re
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')

# ------------------------------------------------------------------ vectors
def V(**kw):
    return {k: Fr(v) for k, v in kw.items() if v != 0}

def vadd(*vs):
    out = {}
    for v in vs:
        for k, c in v.items():
            out[k] = out.get(k, 0) + c
    return {k: c for k, c in out.items() if c != 0}

def vneg(v):
    return {k: -c for k, c in v.items()}

def vsub(a, b):
    return vadd(a, vneg(b))

K1, K2, P, ZERO = V(k1=1), V(k2=1), V(p=1), {}
FAM2 = [V(k1=1), V(p=1, k1=-1), V(k2=1), V(p=1, k2=-1), V(k1=1, k2=-1)]
FAM1 = [V(k1=1), V(p=1, k1=-1)]

def fam_index(v, fam):
    for i, f in enumerate(fam):
        if v == f or v == vneg(f):
            return i + 1
    raise ValueError('momentum %s not in family' % v)

def cs(c):
    c = Fr(c)
    return '(%d)' % c.numerator if c.denominator == 1 else '(%d/%d)' % (c.numerator, c.denominator)

def vstr_idx(v, i):
    if not v:
        return '0'
    return '(' + '+'.join('%s*%s(%s)' % (cs(c), k, i) for k, c in sorted(v.items())) + ')'

def slash(v, line):
    if not v:
        return '0'
    return '(' + '+'.join('%s*g_(%d,%s)' % (cs(c), line, k) for k, c in sorted(v.items())) + ')'

def dot(a, b):
    terms = []
    for ka, ca in a.items():
        for kb, cb in b.items():
            terms.append('%s*%s.%s' % (cs(ca * cb), ka, kb))
    return '(' + '+'.join(terms) + ')' if terms else '0'

def hat(a, b):
    terms = []
    for ka, ca in a.items():
        for kb, cb in b.items():
            if ka == 'p' or kb == 'p':
                continue
            ij = ''.join(sorted([ka[1], kb[1]]))
            terms.append('%s*hh%s' % (cs(ca * cb), ij))
    return '(' + '+'.join(terms) + ')' if terms else '0'

# ------------------------------------------------------------------ diagram term
_ix = [0]

def nid():
    _ix[0] += 1
    return 'jx%d' % _ix[0]

class Term:
    """product of FORM factor strings and a denominator multiset"""
    def __init__(self, fac='1', dens=None, loops=0):
        self.f = [fac]
        self.dens = list(dens or [])
        self.loops = loops

    def mul(self, s):
        self.f.append(s)
        return self

    def den(self, v, n=1):
        self.dens += [v] * n
        return self


class Builder:
    c56 = '-5/6'     # transverse part of BM's finite GG counterterm; '0' gives Paper I's abelian convention

    def __init__(self, scheme):
        self.B = (scheme == 'B')

    def full(self, a, b):
        return '(' + dot(a, b) + ('+' + hat(a, b) if self.B else '') + ')'

    # gluon propagator, both ends plain (barred in BMHV) indices; returns list of (factor, extra dens)
    def gprop(self, i, j, r):
        return [('(-i_)*d_(%s,%s)' % (i, j), [r]),
                ('(-i_)*(-(1-xi))*%s*%s' % (vstr_idx(r, i), vstr_idx(r, j)), [r, r])]

    # gluon propagator with one end at the d-dim YM vertex: returns list of (leg, factor, dens);
    # leg = ('idx', j) (vertex index set to j) or ('vec', r) (vertex contracted with the full vector r), j = far end
    def gprop_v(self, j, r):
        return [(('idx', j), '(-i_)', [r]),
                (('vec', r), '(-i_)*(-(1-xi))*%s' % vstr_idx(r, j), [r, r])]

    def Vym(self, mu, a, b, c, la, lb):
        """V^{mu alpha beta}(a,b,c) contracted: alpha with leg la, beta with leg lb (('idx',i) or ('vec',u))"""
        ab, bc, ca = vsub(a, b), vsub(b, c), vsub(c, a)
        ta, xa = la
        tb, xb = lb
        if ta == 'idx' and tb == 'idx':
            return '(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)' % (mu, xa, vstr_idx(ab, xb), xa, xb, vstr_idx(bc, mu),
                                                                 xb, mu, vstr_idx(ca, xa))
        if ta == 'vec' and tb == 'idx':
            u = xa
            return '(%s*%s+%s*%s+d_(%s,%s)*%s)' % (vstr_idx(u, mu), vstr_idx(ab, xb), vstr_idx(u, xb),
                                                   vstr_idx(bc, mu), xb, mu, self.full(ca, u))
        if ta == 'idx' and tb == 'vec':
            v = xb
            return '(d_(%s,%s)*%s+%s*%s+%s*%s)' % (mu, xa, self.full(ab, v), vstr_idx(v, xa), vstr_idx(bc, mu),
                                                   vstr_idx(v, mu), vstr_idx(ca, xa))
        u, v = xa, xb
        return '(%s*%s+%s*%s+%s*%s)' % (vstr_idx(u, mu), self.full(ab, v), self.full(u, v), vstr_idx(bc, mu),
                                        vstr_idx(v, mu), self.full(ca, u))

    def Vbar(self, mu, a, b, c, i, j):
        return self.Vym(mu, a, b, c, ('idx', i), ('idx', j))

    # two-point insertions X^{gd}(r): list of (factor, dens, loops, label)
    def bubble(self, g, d, r):
        lmap = {(('k1', Fr(1)),): V(k2=1), (('k1', Fr(-1)),): V(k2=-1),
                tuple(sorted(V(p=1, k1=-1).items())): V(p=1, k2=-1),
                tuple(sorted(V(p=-1, k1=1).items())): V(p=-1, k2=1)}
        l = lmap[tuple(sorted(r.items()))]
        lr = vsub(l, r)
        fac = '(-1/2)*g_(2,%s)*%s*g_(2,%s)*%s' % (g, slash(l, 2), d, slash(lr, 2))
        return [(fac, [l, lr], 1, 'bub')]

    def gg_ct(self, g, d, r, eps_inv='epi'):
        """one-loop S2 two-point counterterm vertex, units a S2 (see header of refL5 report for the derivation)"""
        T = '(d_(%s,%s)*%s-%s*%s)' % (g, d, dot(r, r), vstr_idx(r, g), vstr_idx(r, d))
        if not self.B:
            return [('i_*(2/3)*%s*%s' % (eps_inv, T), [], 0, 'ctS')]
        out = [('i_*(2/3)*%s*%s' % (eps_inv, T), [], 0, 'ctS'),
               ('i_*(1/3)*%s*d_(%s,%s)*%s' % (eps_inv, g, d, hat(r, r)), [], 0, 'ctE'),
               ('i_*((%s)*%s+(1/3)*d_(%s,%s)*%s)' % (self.c56, T, g, d, dot(r, r)), [], 0, 'ctF')]
        return out

    def ggg_ct(self):
        """coefficient of the S2 three-gluon counterterm (times f V, or f Vbar in BMHV), units a S2"""
        return '((-2/3)*epi+1/6)' if self.B else '((-2/3)*epi)'

    def inserts(self, g, d, r):
        return self.bubble(g, d, r) + self.gg_ct(g, d, r)


def tri_moms(kmu, kal, kbe, order, fam):
    """fermion triangle propagator momenta in the family.  order 1: Tr[g_mu S(q1) g_al S(q2) g_be S(q3)],
    q2 + kal = q1, q1 + kmu = q3, q3 + kbe = q2.  order 2: Tr[g_mu S(r1) g_be S(r2) g_al S(r3)],
    r2 + kbe = r1, r1 + kmu = r3, r3 + kal = r2."""
    cands = [f for f in fam] + [vneg(f) for f in fam]
    for s in cands:
        if order == 1:
            q2 = s; q1 = vadd(q2, kal); q3 = vadd(q1, kmu)
            assert vadd(q3, kbe) == q2
        else:
            q2 = s; q1 = vadd(q2, kbe); q3 = vadd(q1, kmu)
            assert vadd(q3, kal) == q2
        try:
            for q in (q1, q2, q3):
                fam_index(q, fam)
            return q1, q2, q3
        except ValueError:
            continue
    raise ValueError('no triangle routing')


# ------------------------------------------------------------------ the vertex diagrams
def vertex_terms(scheme, kin, part, tri_sign2='-1'):
    """part: 'ab1' (one-loop abelian), 'na1' (one-loop non-abelian), 'abS2', 'naS2' (S2 two-loop + ct graphs).
    Returns list of (label, Term).  Ratio to the tree i gamma^mu (open line, external index mu).
    colour (stripped): ab: T^x T^a T^x; na: f^{axy} T^y T^x; S2 from the fermion loop: S2."""
    bld = Builder(scheme)
    if kin == 1:
        pin, pout, q = P, P, ZERO
        f1 = f2 = vsub(P, K1)          # abelian: gluon k1
        r1, r2 = vneg(K1), K1          # non-abelian: gluon momenta into the line
    else:
        pin, pout, q = ZERO, P, P
        f1, f2 = vneg(K1), vsub(P, K1)
        r1, r2 = K1, vsub(P, K1)
    fN = vadd(pin, r1)
    out = []
    if part in ('ab1', 'abS2'):
        nu, rho = nid(), nid()
        line = '(1/i_)*i_*g_(1,%s)*i_*%s*i_*g_(1,mu)*i_*%s*i_*g_(1,%s)' % (nu, slash(f2, 1), slash(f1, 1), rho)
        base_d = [f2, f1]
        if part == 'ab1':
            for fac, dd in bld.gprop(nu, rho, K1):
                out.append(('ab1', Term(line + '*i_', base_d + dd, 1).mul(fac)))
        else:
            g, d = nid(), nid()
            for f1_, d1 in bld.gprop(nu, g, K1):
                for f2_, d2 in bld.gprop(d, rho, K1):
                    for fx, dx, lx, lab in bld.inserts(g, d, K1):
                        t = Term(line + '*i_', base_d + d1 + d2 + dx, 1 + lx).mul(f1_).mul(f2_).mul(fx)
                        if lx:
                            t.mul('i_')
                        out.append(('ab.' + lab, t))
        return out
    # non-abelian skeleton: line gamma^nu S(fN) gamma^rho, gluon1 (r1) at rho, gluon2 (r2) at nu
    nu, rho = nid(), nid()
    line = '(1/i_)*i_*g_(1,%s)*i_*%s*i_*g_(1,%s)' % (nu, slash(fN, 1), rho)
    base_d = [fN]
    a, b, c = q, vneg(r1), vneg(r2)       # incoming momenta at the YM vertex: (mu, a), (alpha, b), (beta, c)
    if part == 'na1':
        for la, fa, da in bld.gprop_v(rho, r1):
            for lb, fb, db in bld.gprop_v(nu, r2):
                t = Term(line + '*i_', base_d + da + db, 1).mul(fa).mul(fb).mul(bld.Vym('mu', a, b, c, la, lb))
                out.append(('na1', t))
        return out
    # S2: (1) gluon1 dressed, (2) gluon2 dressed
    for which in (1, 2):
        g, d = nid(), nid()
        if which == 1:
            # vertex -- D(r1)_{al g} X^{g d} D(r1)_{d rho} -- line ; gluon2 plain D(r2) vertex--nu
            for la, fa, da in bld.gprop_v(g, r1):
                for f2_, d2 in bld.gprop(d, rho, r1):
                    for lb, fb, db in bld.gprop_v(nu, r2):
                        for fx, dx, lx, lab in bld.inserts(g, d, r1):
                            t = Term(line + '*i_', base_d + da + d2 + db + dx, 1 + lx)
                            t.mul(fa).mul(f2_).mul(fb).mul(fx).mul(bld.Vym('mu', a, b, c, la, lb))
                            if lx:
                                t.mul('i_')
                            out.append(('na.g1.' + lab, t))
        else:
            for lb, fb, db in bld.gprop_v(g, r2):
                for f2_, d2 in bld.gprop(d, nu, r2):
                    for la, fa, da in bld.gprop_v(rho, r1):
                        for fx, dx, lx, lab in bld.inserts(g, d, r2):
                            t = Term(line + '*i_', base_d + da + d2 + db + dx, 1 + lx)
                            t.mul(fa).mul(f2_).mul(fb).mul(fx).mul(bld.Vym('mu', a, b, c, la, lb))
                            if lx:
                                t.mul('i_')
                            out.append(('na.g2.' + lab, t))
    # (3) fermion triangle in place of the YM vertex: V -> (i/2)(t1 - t2),
    #     t = (-1/2) Tr[(i g)(i S)(i g)(i S)(i g)(i S)] x i(loop)
    al, be = nid(), nid()
    for order, sign in ((1, '1'), (2, tri_sign2)):
        q1, q2, q3 = tri_moms(a, b, c, order, FAM2)
        if order == 1:
            tr = 'g_(2,mu)*%s*g_(2,%s)*%s*g_(2,%s)*%s' % (slash(q1, 2), al, slash(q2, 2), be, slash(q3, 2))
        else:
            tr = 'g_(2,mu)*%s*g_(2,%s)*%s*g_(2,%s)*%s' % (slash(q1, 2), be, slash(q2, 2), al, slash(q3, 2))
        tfac = '(i_/2)*(%s)*(-1/2)*(i_^6)*i_*%s' % (sign, tr)
        for fa, da in bld.gprop(al, rho, r1):
            for fb, db in bld.gprop(be, nu, r2):
                t = Term(line + '*i_', base_d + da + db + [q1, q2, q3], 2).mul(fa).mul(fb).mul(tfac)
                out.append(('na.tri%d' % order, t))
    # (4) three-gluon counterterm (barred in BMHV): plain propagators
    for fa, da in bld.gprop(al, rho, r1):
        for fb, db in bld.gprop(be, nu, r2):
            t = Term(line + '*i_', base_d + da + db, 1).mul(fa).mul(fb).mul(bld.ggg_ct()).mul(
                bld.Vbar('mu', a, b, c, al, be))
            out.append(('na.GGGct', t))
    return out


# ------------------------------------------------------------------ FORM driver
HEAD = r"""#-
#include- forcer.h
S xi,epi,dd,hh11,hh12,hh22,M11,M12,M22,M1p,M2p,Mpp,F11,F12,F22,F1p,F2p,G11,G12,G22,h11,h12,h22;
#include- hatmom.h
S den1,...,den5;
V k1,k2,p;
"""

def form_program(groups, scheme, projs, nloopsmap, outfile):
    """groups: dict name -> list of Term (all with same loop number); projs: dict pname -> projector string
    (multiplies the open-line expression; external index mu).  Writes expressions name_pname."""
    dim = '4' if scheme == 'B' else 'dd'
    idx = sorted({m for g in groups.values() for t in g for s in t.f for m in re.findall(r'\bjx\d+\b', s)},
                 key=lambda s: int(s[2:]))
    lines = [HEAD, 'I mu=%s%s;' % (dim, ''.join(',%s=%s' % (i, dim) for i in idx))]
    trace = 'trace4' if scheme == 'B' else 'tracen'
    names = []
    for gname, terms in groups.items():
        for pn, pj in projs.items():
            body = []
            for t in terms:
                dc = {}
                fam = FAM2 if t.loops == 2 else FAM1
                for v in t.dens:
                    j = fam_index(v, fam)
                    dc[j] = dc.get(j, 0) + 1
                dstr = '*'.join('den%d^%d' % (j, n) for j, n in sorted(dc.items()))
                body.append('+' + '*'.join(t.f) + '*' + dstr + '*(-1)^%d' % len(t.dens))
            nm = '%s%s' % (gname, pn)
            names.append((nm, terms[0].loops))
            lines.append('L %s = (%s)*%s;' % (nm, '\n'.join(body), pj))
    lines.append('%s,1;\n%s,2;\n.sort' % (trace, trace))
    hsub = '-(F11-h11)', '-(F12-h12)', '-(F22-h22)'
    if scheme != 'B':
        hsub = '-F11', '-F12', '-F22'
    lines.append("""id k1.k1 = M11; id k1.k2 = M12; id k2.k2 = M22; id k1.p = M1p; id k2.p = M2p; id p.p = Mpp;
* Minkowski -> Euclidean (barred dots and hat products), barred = full - hat; hat average
id M11 = %s; id M12 = %s; id M22 = %s; id M1p = -F1p; id M2p = -F2p; id Mpp = -1;
id hh11 = -h11; id hh12 = -h12; id hh22 = -h22;
id dd = 4-2*ep;
.sort
Multiply h11*h12*h22;
id h11^n1?*h12^n2?*h22^n3? = HM(n1-1,n2-1,n3-1);
id G11 = F11 - F1p^2; id G12 = F12 - F1p*F2p; id G22 = F22 - F2p^2;
.sort""" % hsub)
    nl = names[0][1]
    assert all(n == nl for _, n in names)
    if nl == 2:
        lines.append('id F11 = p1.p1; id F12 = p1.p3; id F22 = p3.p3; id F1p = p1.Q; id F2p = p3.Q;')
        lines.append('id den1^n? = p1.p1^-n; id den2^n? = p2.p2^-n; id den3^n? = p3.p3^-n; id den4^n? = p4.p4^-n; id den5^n? = p5.p5^-n;')
        lines.append('Multiply vx(Q,-p1,-p2)*vx(p1,-p3,-p5)*vx(p2,p5,-p4)*vx(p3,p4,-Q);')
    else:
        lines.append('id F11 = p1.p1; id F1p = p1.Q;')
        lines.append('id den1^n? = p1.p1^-n; id den2^n? = p2.p2^-n;')
        lines.append('Multiply vx(Q,-p1,-p2)*vx(p1,p2,-Q);')
    lines.append('.sort')
    lines.append('#$bad = 0;\nif (match(HM(?a))||match(k1.k1)||match(k1.k2)||match(k2.k2)||match(k1.p)||match(k2.p)||match(h11)||match(h12)||match(h22)||match(hh11)||match(hh12)||match(hh22)||match(M11)||match(G11)||match(F11)||match(F12)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER\n#terminate\n#endif')
    lines.append('#call Forcer(msbarexpand=4,keepzeta2)\nB ep;\n.sort\nFormat nospaces;\nFormat 250;')
    for nm, _ in names:
        lines.append('#write <%s> "%s=%%E;", %s' % (outfile, nm, nm))
    lines.append('.end')
    return '\n'.join(lines), names


def run_form(prog, tag):
    wd = os.path.join(HERE, 'work')
    os.makedirs(wd, exist_ok=True)
    fn = os.path.join(wd, tag + '.frm')
    open(fn, 'w').write(prog)
    out = os.path.join(wd, tag + '.res')
    if os.path.exists(out):
        os.remove(out)
    env = dict(os.environ, OMP_NUM_THREADS='1')
    r = subprocess.run(['nice', '-n', '19', FORM, '-q', '-p', FORCER + ':' + HERE, tag + '.frm'], cwd=wd,
                       capture_output=True, text=True, env=env)
    if r.returncode != 0 or not os.path.exists(out):
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-2000:])
        raise RuntimeError('FORM failed: ' + tag)
    return open(out).read()


def parse(res):
    import sympy as sp
    ep, xi, z2, z3, z4, z5 = sp.symbols('ep xi z2 z3 z4 z5')
    out = {}
    txt = res.replace('\n', '')
    for stmt in txt.split(';'):
        stmt = stmt.strip()
        if not stmt:
            continue
        nm, ex = stmt.split('=', 1)
        out[nm.strip()] = sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=dict(ep=ep, xi=xi, z2=z2, z3=z3, z4=z4, z5=z5))
    return out
