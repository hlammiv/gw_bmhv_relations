"""Referee J5n: own multi-loop FORM/Forcer engine (explicit fermion loops, explicit inner bubbles).
Euclidean rules as in eng1.py.  BMHV: fermion traces with barred vectors b_i and free indices; the trace metric is
renamed dbar; contraction rules turn every object touching a barred index into its barred part; b_i.b_j = l_i.l_j - h_ij,
hat moments from hm.py (own table), T_ij = l_i.l_j - l_i.Q l_j.Q.  NDR: d-dim traces (gamma5-odd dropped).
A graph = list of FORM factors (strings in l1..l3, b1..b3, Q, indices), trace strings, a list of propagators
(u, v, momentum dict, power) used for Forcer's vx() and denominators, the loop momenta l_i = momentum of a chosen propagator."""
import os, subprocess, json, hashlib, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.environ.get('FORMBIN', os.path.expanduser("~/opt/form/bin/form"))
FORCER = os.environ.get('FORCERDIR', os.path.expanduser("~/opt/src/forcer"))
HDRF = os.environ.get('FORMHDR', os.path.join(HERE, "..", "trackM4", "form_hdr.txt"))
FW = os.path.join(HERE, "fw")
ep, L, xi = sp.symbols('ep L xi')
z2, z3, z4, z5 = sp.symbols('z2 z3 z4 z5')
LOOPV = ['l1', 'l2', 'l3']
BARV = {'l1': 'b1', 'l2': 'b2', 'l3': 'b3', 'Q': 'Q'}


def vsum(m, bar=False):
    """momentum dict -> FORM vector sum with index placeholder %s"""
    t = []
    for k, c in sorted(m.items()):
        if c == 0: continue
        nm = BARV[k] if bar else k
        t.append('%+d*%s(%%(i)s)' % (c, nm))
    return '(' + ''.join(t) + ')' if t else '0'


def comp(m, i, bar=False):
    return vsum(m, bar) % {'i': i}


def slash(m, line, bar):
    t = []
    for k, c in sorted(m.items()):
        if c == 0: continue
        nm = BARV[k] if bar else k
        t.append('%+d*g_(%d,%s)' % (c, line, nm))
    return '(' + ''.join(t) + ')'


def dotf(m1, m2, bar=False):
    t = []
    for a, ca in m1.items():
        for b, cb in m2.items():
            if ca * cb == 0: continue
            A = BARV[a] if bar else a; B = BARV[b] if bar else b
            t.append('%+d*%s.%s' % (ca * cb, A, B))
    return '(' + ''.join(t) + ')' if t else '0'


def add(*ms):
    o = {}
    for s, m in ms:
        for k, v in m.items(): o[k] = o.get(k, 0) + s * v
    return {k: v for k, v in o.items() if v}


class Graph:
    def __init__(self, scheme, nloops):
        self.s = scheme; self.bm = scheme == 'B'; self.nl = nloops
        self.fac = []        # FORM factor strings
        self.tr = []         # trace strings (line numbers)
        self.props = []      # (u, v, mom, power)
        self.coef = sp.Integer(1)
        self.loopmap = {}    # l_i -> propagator number
        self.nidx = 0
        self.nline = 0
    def idx(self):
        self.nidx += 1
        return 'm%d' % self.nidx
    def prop(self, u, v, mom, power=1):
        self.props.append((u, v, mom, power))
        return len(self.props)
    def setloop(self, l, pnum):
        self.loopmap[l] = pnum
    def met(self, a, b):
        return 'd_(%s,%s)' % (a, b)
    def gluon(self, m, n, q, pnum):
        """gluon propagator numerator (d - cc q q / q^2) between indices m,n; q.q = line pnum; 1/q^2 given by the line"""
        self.fac.append('(d_(%s,%s)-cc*%s*%s*IP%d)' % (m, n, comp(q, m), comp(q, n), pnum))
    def fermion_loop(self, order, inflow, lname, verts, colour):
        """order: vertex names in trace order; inflow: momentum entering each vertex from outside the loop;
        verts: per vertex the gamma index (string); propagator momenta x_i (into V_i from V_{i+1}); x_n = lname.
        returns list of propagator momenta x_i (dicts).  Factor -1/2 (Weyl, gamma5-odd dropped)."""
        n = len(order)
        x = [None] * n
        x[n - 1] = {lname: 1}
        x[0] = add((1, x[n - 1]), (-1, inflow[order[0]]))
        for i in range(1, n - 1):
            x[i] = add((1, x[i - 1]), (-1, inflow[order[i]]))
        chk = add((1, x[n - 2] if n > 1 else x[0]), (-1, x[n - 1]), (-1, inflow[order[n - 1]]))
        assert not chk, chk
        self.nline += 1
        ln = self.nline
        s = '*'.join('g_(%d,%s)*%s' % (ln, verts[order[i]], slash(x[i], ln, self.bm)) for i in range(n))
        self.tr.append((ln, s))
        self.coef *= sp.Rational(-1, 2) * colour
        pn = []
        for i in range(n):
            # line from V_{i+1} to V_i carries x_i
            pn.append(self.prop(order[(i + 1) % n], order[i], x[i]))
        return x, pn
    def form(self, tag, msbar, extra_decl=''):
        o = [l for l in open(HDRF).read().split('\n') if l.strip()]
        o += ['#include- forcer.h', 'S cc,DD,INV3,IEP,' + ','.join('IP%d' % (i + 1) for i in range(len(self.props))) + ';',
              'S h11,h12,h13,h22,h23,h33,T11,T12,T13,T22,T23,T33;', 'CF HM, dbar(symmetric);',
              'V l1,l2,l3,b1,b2,b3,v1,v2;', 'Set LV: l1,l2,l3;', 'Set BV: b1,b2,b3;', 'Set BVQ: b1,b2,b3,Q;',
              'Dimension DD;', 'I ' + ','.join('m%d' % (i + 1) for i in range(max(self.nidx, 3))) + ';', extra_decl]
        for ln, s in self.tr:
            o.append('L TR%d = %s;' % (ln, s))
        for ln, _ in self.tr:
            o.append('tracen,%d;' % ln)
        o.append('.sort')
        if self.bm and self.tr:
            o += ['id d_(m1?,m2?) = dbar(m1,m2);', '.sort']
        body = '*'.join(['TR%d' % ln for ln, _ in self.tr] + self.fac) or '1'
        if self.tr:
            o.append('Drop ' + ','.join('TR%d' % ln for ln, _ in self.tr) + ';')
        o.append('L F = %s;' % body)
        o.append('.sort')
        if self.bm:
            o += ['repeat;',
                  'id dbar(v1?LV?BV,m1?) = dbar(v1,m1);',
                  'id dbar(v1?BVQ,v2?BVQ) = v1.v2;',
                  'id dbar(v1?BVQ,m1?) = v1(m1);',
                  'id dbar(m1?,m2?)*dbar(m2?,m3?) = dbar(m1,m3);',
                  'id dbar(m1?,m1?) = 4;']
            for l in LOOPV:
                o.append('id dbar(m1?,m2?)*%s(m2?) = %s(m1);' % (l, BARV[l]))
            for b in ('b1', 'b2', 'b3', 'Q'):
                o.append('id dbar(m1?,m2?)*%s(m2?) = %s(m1);' % (b, b))
            o += ['endrepeat;', '.sort']
            for i in range(1, 4):
                for j in range(1, 4):
                    o.append('id b%d.l%d = b%d.b%d;' % (i, j, i, j))
                o.append('id b%d.Q = l%d.Q;' % (i, i))
            o.append('.sort')
            # anything left with dbar or free index is an error -> check later via output
            for i in range(1, 4):
                for j in range(i, 4):
                    o.append('id b%d.b%d = l%d.l%d - h%d%d;' % (i, j, i, j, i, j))
            o += ['.sort', 'PolyRatFun rat;', 'multiply h11*h12*h13*h22*h23*h33;',
                  'id h11^n1?*h12^n2?*h13^n3?*h22^n4?*h23^n5?*h33^n6? = HM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);',
                  '.sort', '#include- %s' % os.path.join(FW, os.environ.get('HMFILE', 'hm5.h')), '.sort']
            for i in range(1, 4):
                for j in range(i, 4):
                    o.append('id T%d%d = l%d.l%d - l%d.Q*l%d.Q;' % (i, j, i, j, i, j))
        else:
            o += ['PolyRatFun rat;']
        o += ['id IEP = rat(1,ep);', 'id DD = rat(4-2*ep,1);', 'id INV3 = rat(1,3-2*ep);', 'id Q.Q = 1;']
        # propagators and vertices
        den = []
        vx = {}
        self.merge2()
        for k, (u, v, mom, pw) in enumerate(self.props, 1):
            if pw == 0:
                a = self.alias[k]
                o.append('id IP%d = 1/p%d.p%d;' % (k, a, a)); continue
            den.append('1/p%d.p%d^%d' % (k, k, pw))
            vx.setdefault(u, []).append('-p%d' % k)
            vx.setdefault(v, []).append('p%d' % k)
            o.append('id IP%d = 1/p%d.p%d;' % (k, k, k))
        vx.setdefault(self.qin, []).append('Q')
        vx.setdefault(self.qout, []).append('-Q')
        o.append('multiply %s*%s;' % ('*'.join(den), '*'.join('vx(%s)' % ','.join(a) for a in vx.values())))
        al = getattr(self, 'alias', {}); sg = getattr(self, 'sign', {})
        for l, pn in self.loopmap.items():
            sgn = sg.get(pn, 1)
            tgt = pn
            while tgt in al: tgt = al[tgt]
            o.append('id %s = %s;' % (l, ('p%d' if sgn > 0 else '-p%d') % tgt))
        o += ['.sort', 'PolyRatFun;', '#call Forcer(msbarexpand=%d,keepzeta2)' % msbar, 'B ep,cc;', '.sort',
              'Format nospaces;', 'Format 255;', '#write <%s.res> "(%%E)", F' % tag, '.end']
        return '\n'.join(o)

    def merge2(self):
        """merge lines through two-valent vertices (zero-momentum external gluon): keep the first line, raise its
        power, mark the second with power 0 (its IP symbol still maps to the same momentum squared)"""
        while True:
            cnt = {}
            for k, (u, v, mom, pw) in enumerate(self.props):
                if pw == 0: continue
                cnt.setdefault(u, []).append(k); cnt.setdefault(v, []).append(k)
            ext = {self.qin, self.qout}
            two = [x for x, ks in cnt.items() if len(ks) == 2 and x not in ext]
            if not two: return
            x = two[0]
            k1, k2 = cnt[x]
            u1, v1, m1, p1 = self.props[k1]; u2, v2, m2, p2 = self.props[k2]
            # orient both u->x->v
            self.sign = getattr(self, 'sign', {})
            s1 = s2 = 1
            if v1 != x: u1, v1, m1 = v1, u1, {a: -b for a, b in m1.items()}; s1 = -1
            if u2 != x: u2, v2, m2 = v2, u2, {a: -b for a, b in m2.items()}; s2 = -1
            self.sign[k1 + 1] = self.sign.get(k1 + 1, 1) * s1
            self.sign[k2 + 1] = self.sign.get(k2 + 1, 1) * s2
            assert m1 == m2, (m1, m2)
            self.props[k1] = (u1, v2, m1, p1 + p2)
            self.props[k2] = (u2, v2, m2, 0)
            self.alias = getattr(self, 'alias', {}); self.alias[k2 + 1] = k1 + 1

    def run(self, tag, order=0):
        cache = os.path.join(FW, tag + '.json')
        if os.path.exists(cache):
            return sp.sympify(json.load(open(cache))['v'])
        msbar = self.nl + order + 1
        src = self.form(tag, msbar)
        open(os.path.join(FW, tag + '.frm'), 'w').write(src)
        r = subprocess.run([FORM, '-p', FORCER, '-q', '-t', FW, tag + '.frm'], cwd=FW, capture_output=True, text=True)
        fn = os.path.join(FW, tag + '.res')
        if not os.path.exists(fn):
            raise RuntimeError(tag + '\n' + r.stdout[-3000:] + r.stderr[-2000:])
        txt = open(fn).read().replace('\n', '').replace(' ', '').replace('\\', '').replace('^', '**')
        os.remove(fn)
        cc = sp.Symbol('cc')
        for bad in ('dbar', 'HM', 'm1', 'h1', 'T1', 'b1', 'vx', 'rat'):
            if bad in txt:
                raise RuntimeError('leftover %s in %s: %s' % (bad, tag, txt[:500]))
        v = sp.sympify(txt, locals={'ep': ep, 'cc': cc, 'z2': z2, 'z3': z3, 'z4': z4, 'z5': z5})
        v = sp.expand(v.subs(cc, 1 - xi) * self.coef)
        # restore L dependence and truncate
        v = sp.expand(sp.series(v * sp.exp(-self.nl * ep * L), ep, 0, order + 1).removeO())
        json.dump({'v': str(v)}, open(cache, 'w'))
        return v
