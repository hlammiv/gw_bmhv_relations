"""Track J4c: automatic grouping for the subtracted two-loop mode rule (B9 / J4 remainder).

Everything is generated from graph data; no counterterm group, routing or region is chosen by hand.

Pipeline, for each two-loop graph Gamma and each Ward-violation site j (a hat insertion on line j, or the
closed-loop defect at the external vertex):
  1. route: the outer momentum q is the momentum of the site line(s); the inner momentum r is the other one;
     outer lines = lines without r.
  2. forest rule R_j: the inner loop (the unique one-loop subgraph that avoids j) is subtracted by its own MS
     pole, computed from the inner integral itself (K = pole part at fixed d-dim q).  This IS the BMHV
     singular counterterm of that subgraph, evanescent parts included; subgraphs containing j get no
     counterterm.
  3. large-mode-mass expansion: hard region (Taylor in p to the requested order, inner bubble exact in eps at
     d-dim external q, outer 4D integral at fixed mu) -> c_1; counterterm term -> c_0; soft regions found by
     scanning the inner lines (every shift r -> r - alpha q that makes >= 2 inner lines with distinct
     p-offsets soft), lambda-expanded to the requested power -> c_0(p).
  4. lemma: contribution -c_0 - c_1/2.
Finite counterterm graphs are one-loop and are computed directly in d dimensions (no mode rule needed).

Conventions (as calc/refJ4): Minkowski, d = 4 - 2 eps, measure e^{eps gE} d^dk/(i pi^{d/2}) per loop,
vertex i gb^a (times colour), fermion i vslash_bar/v^2, gauge -i[g - (1-xi) v v/v^2]/v^2, loop factor i,
Ward insertion on a fermion line of momentum v: -i vhat^2 gb^mu/(v^2)^2, kinetic counterterm i c vslash_bar,
missing vertex of a kinetic counterterm without vertex partner: -i c gb^mu.
Open line: x-projection P1 = tr[gb_mu X^mu]/(16 i) = x + y/4,  P2 = tr[pslash p_mu X^mu]/(4 i pbar^2) = x + y.
"""
import os, subprocess, itertools, functools, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')
HDR = os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')

eps, xi, dl, lam, tt = sp.symbols('epsilon xi delta lambda t')
z2, Lp = sp.symbols('zeta2 L')
CF, CA = sp.symbols('C_F C_A')
gx = 1 - xi
d = 4 - 2*eps
nh = -2*eps
I = sp.I

# ------------------------------------------------------------------ dot-product symbols
def _sym(nm): return sp.Symbol(nm)
NAMES0 = ('k', 'l', 'p')       # graph basis
NAMES1 = ('q', 'r', 'p')       # routed basis: q outer, r inner
def bsym(names, i, j):
    a, b = sorted([names[i], names[j]])
    return _sym(a + b)
def hsym(names, i, j):
    a, b = sorted([names[i], names[j]])
    return _sym('H' + a + b)
def bdot(m1, m2, names=NAMES0):
    s = 0
    for i in range(3):
        for j in range(3):
            if m1[i] and m2[j]:
                s += m1[i]*m2[j]*bsym(names, i, j)
    return s
def hdot(m1, m2, names=NAMES0):
    s = 0
    for i in range(2):
        for j in range(2):
            if m1[i] and m2[j]:
                s += m1[i]*m2[j]*hsym(names, i, j)
    return s
def ddot(m1, m2, names=NAMES0):
    return bdot(m1, m2, names) + hdot(m1, m2, names)

qq, qr, qp, rr, rp, pp = [_sym(s) for s in ('qq', 'qr', 'pq', 'rr', 'pr', 'pp')]
Hqq, Hqr, Hrr = [_sym(s) for s in ('Hqq', 'Hqr', 'Hrr')]
Mx = sp.Symbol('M')            # -q^2 (d-dim), = mu^2 - qbar^2
uq, up, uw, hu, hw, xF = sp.symbols('u_q u_p w h_u h_w x')

def normsign(m):
    for c in m:
        if c != 0:
            return tuple(m) if c > 0 else tuple(-x for x in m)
    raise ValueError('zero momentum')

# ------------------------------------------------------------------ FORM traces
_trace_cache = {}
def form_eval(exprs, tag='t'):
    """exprs: list of FORM product strings (traces g_(1,..), g_(2,..) times tensors). Returns sympy polys in
    the bar dot products kk,kl,kp,ll,lp,pp."""
    todo = [e for e in dict.fromkeys(exprs) if e not in _trace_cache]
    if todo:
        os.makedirs(FW, exist_ok=True)
        idx = set()
        import re
        for e in todo:
            for m in re.findall(r'\b(a\d+|mu)\b', e):
                idx.add(m)
        lines = [open(HDR).read().strip(), 'Off statistics;', 'Dimension 4;', 'Vectors k,l,p;',
                 'Indices ' + ','.join(sorted(idx)) + ';' if idx else '', 'Symbols kk,kl,kp,ll,lp,pp;']
        for i, e in enumerate(todo):
            lines.append('Local T%d = %s;' % (i, e))
        lines += ['trace4,1;', 'trace4,2;', 'contract;', 'id k.k = kk;', 'id k.l = kl;', 'id k.p = kp;',
                  'id l.l = ll;', 'id l.p = lp;', 'id p.p = pp;', '.sort', 'Format nospaces;', 'Format 250;',
                  'Print;', '.end']
        fn = os.path.join(FW, 'tr_%s.frm' % tag)
        open(fn, 'w').write('\n'.join(l for l in lines if l) + '\n')
        res = subprocess.run([FORM, '-q', fn], capture_output=True, text=True, cwd=FW)
        if res.returncode != 0:
            print(res.stdout[-3000:], res.stderr[-3000:]); sys.exit(1)
        out = {}; cur = None; buf = ''
        loc = {s: _sym(s) for s in ('kk', 'kl', 'kp', 'll', 'lp', 'pp')}
        for ln in res.stdout.splitlines():
            ln = ln.strip()
            if not ln: continue
            if cur is None and ln.startswith('T') and '=' in ln:
                cur = int(ln[1:ln.index('=')]); buf = ln[ln.index('=') + 1:]
            elif cur is not None:
                buf += ln
            if cur is not None and buf.endswith(';'):
                out[cur] = sp.sympify(buf[:-1].replace('^', '**'), locals=loc); cur = None; buf = ''
        for i, e in enumerate(todo):
            _trace_cache[e] = sp.expand(out.get(i, sp.Integer(0)))
    return [_trace_cache[e] for e in exprs]

def fvec(m, ind):
    """FORM bar vector component m(ind)."""
    parts = []
    for c, n in zip(m, NAMES0):
        if c: parts.append('(%d)*%s(%s)' % (c, n, ind))
    return '(' + '+'.join(parts) + ')' if parts else '0'
def fslash(m, line):
    parts = []
    for c, n in zip(m, NAMES0):
        if c: parts.append('(%d)*g_(%d,%s)' % (c, line, n))
    return '(' + '+'.join(parts) + ')'

# ------------------------------------------------------------------ graph -> integrand terms
class Term:
    __slots__ = ('c', 'num', 'dens', 'tag')
    def __init__(self, c, num, dens, tag=''):
        self.c, self.num, self.dens, self.tag = c, num, dens, tag

def add_den(dens, m, pw):
    m = normsign(m)
    dens[m] = dens.get(m, 0) + pw

def build(chains, glines, triples, coef, projs, mu_proj=True):
    """chains: list of (line_number, items, closed); items as in the module docstring:
         ('V',a) ('S',m) ('I',m) ('K',m,c) ('M',c) ('P',) ('D',min,mout)
       glines: list of (end1, end2, options); end = ('f', a) | ('t', name, slot);
         options: list of (kind, const, dens_dict, fsym) with kind 'metric' or ('vector', m) .
       triples: name -> [m0, m1, m2] incoming momenta (slots 0,1,2), Lorentz part of g f V.
       projs: list of projector names: 'P1' (gb_mu ... ), 'P2' (pslash, mu -> p), 'none'.
       Returns dict proj -> list of Term (numerators already traced)."""
    out = {pj: [] for pj in projs}
    for choice in itertools.product(*[gl[2] for gl in glines]):
        const = sp.sympify(coef); dens = {}; fsym = sp.Integer(1); facs = []
        slots = {}
        for (e1, e2, _), opt in zip(glines, choice):
            kind, c, dd, fs = opt
            const *= c; fsym *= fs
            for m, pw in dd.items(): add_den(dens, m, pw)
            if kind == 'metric':
                if e1[0] == 'f' and e2[0] == 'f':
                    facs.append('d_(%s,%s)' % (e1[1], e2[1]))
                elif e1[0] in ('f', 'x') and e2[0] == 't':
                    slots[(e2[1], e2[2])] = ('idx', e1[1])
                elif e2[0] in ('f', 'x') and e1[0] == 't':
                    slots[(e1[1], e1[2])] = ('idx', e2[1])
                else:
                    raise NotImplementedError('gauge-gauge metric')
            else:
                m = kind[1]
                for e in (e1, e2):
                    if e[0] == 'f': facs.append(fvec(m, e[1]))
                    else: slots[(e[1], e[2])] = ('vec', m)
        # triple vertices: product over vertices of 3 terms each
        tv_terms = [[('', sp.Integer(1))]]
        for name, ms in triples.items():
            sl = [slots[(name, s)] for s in range(3)]
            opts = []
            for (i, j, k_) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                diff = tuple(a - b for a, b in zip(ms[i], ms[j]))
                f1, s1 = _metric(sl[i], sl[j])
                f2, s2 = _vecslot(diff, sl[k_])
                opts.append(('*'.join(x for x in (f1, f2) if x), s1*s2))
            tv_terms.append(opts)
        for tvc in itertools.product(*tv_terms):
            tfac = [x[0] for x in tvc if x[0]]
            tsym = sp.Integer(1)
            for x in tvc: tsym *= x[1]
            if tsym == 0: continue
            cc = const; dd = dict(dens)
            chain_strs = {pj: [] for pj in projs}
            for (line, items, closed) in chains:
                ch = []
                for it in items:
                    t_ = it[0]
                    if t_ == 'V':
                        cc *= I; ch.append('g_(%d,%s)' % (line, it[1]))
                    elif t_ == 'S':
                        cc *= I; ch.append(fslash(it[1], line)); add_den(dd, it[1], 1)
                    elif t_ == 'I':
                        cc *= -I; ch.append('g_(%d,mu)' % line); add_den(dd, it[1], 2)
                        cc *= hdot(it[1], it[1])
                    elif t_ == 'K':
                        cc *= I*it[2]; ch.append(fslash(it[1], line))
                    elif t_ == 'M':
                        cc *= -I*it[1]; ch.append('g_(%d,mu)' % line)
                    elif t_ == 'P':
                        cc *= I; ch.append('g_(%d,p)' % line)
                    elif t_ == 'D':
                        cc *= I**3 * hdot(it[1], it[1]); ch.append('g_(%d,p)' % line)
                        add_den(dd, it[1], 1); add_den(dd, it[2], 1)
                    else:
                        raise ValueError(t_)
                if closed:
                    cc *= sp.Rational(-1, 2)     # fermion loop, P_R
                for pj in projs:
                    s = list(ch)
                    if not closed and pj in ('P1', 'P2'):
                        s = ['g_(%d,mu)' % line] + s
                    chain_strs[pj].append(s)
            for pj in projs:
                strs = []
                for s in chain_strs[pj]:
                    strs += s
                e = '*'.join(strs + facs + tfac)
                if pj == 'P2':
                    e = e.replace(',mu)', ',p)').replace('(mu)', '(p)')
                out[pj].append((cc*fsym*tsym, e, dd))
    res = {}
    for pj in projs:
        trs = form_eval([e for _, e, _ in out[pj]])
        lst = []
        for (cc, _, dd), tr in zip(out[pj], trs):
            if tr == 0: continue
            lst.append(Term(sp.Integer(1), sp.expand(cc*tr), dd))
        res[pj] = lst
    return res

def _metric(s1, s2):
    if s1[0] == 'idx' and s2[0] == 'idx': return 'd_(%s,%s)' % (s1[1], s2[1]), sp.Integer(1)
    if s1[0] == 'idx': return fvec(s2[1], s1[1]), sp.Integer(1)
    if s2[0] == 'idx': return fvec(s1[1], s2[1]), sp.Integer(1)
    return '', ddot(s1[1], s2[1])
def _vecslot(v, s):
    if all(c == 0 for c in v): return '', sp.Integer(0)
    if s[0] == 'idx': return fvec(v, s[1]), sp.Integer(1)
    return '', ddot(v, s[1])

def gauge(m):
    """standard gauge propagator options for momentum m."""
    return [('metric', -I, {normsign(m): 1}, sp.Integer(1)), (('vector', m), I*gx, {normsign(m): 2}, sp.Integer(1))]

# ------------------------------------------------------------------ rerouting
def reroute_map(qmom):
    a, b, c = qmom
    if a != 0:
        kn = (sp.Rational(1, a), sp.Rational(-b, a), sp.Rational(-c, a)); ln = (0, 1, 0)
    elif b != 0:
        ln = (sp.Rational(1, b), 0, sp.Rational(-c, b)); kn = (0, 1, 0)
    else:
        raise ValueError
    E = {0: kn, 1: ln, 2: (0, 0, 1)}
    sub = {}
    for i in range(3):
        for j in range(i, 3):
            sub[bsym(NAMES0, i, j)] = sp.expand(bdot(E[i], E[j], NAMES1))
    for i in range(2):
        for j in range(i, 2):
            sub[hsym(NAMES0, i, j)] = sp.expand(hdot(E[i], E[j], NAMES1))
    def mom(m):
        return tuple(sp.nsimplify(m[0]*E[0][x] + m[1]*E[1][x] + m[2]*E[2][x]) for x in range(3))
    return sub, mom

def reroute(terms, qmom):
    sub, mom = reroute_map(qmom)
    out = []
    for T in terms:
        dd = {}
        for m, pw in T.dens.items():
            mm = mom(m)
            assert all(sp.Integer(x) == x for x in mm), mm
            add_den(dd, tuple(int(x) for x in mm), pw)
        out.append(Term(T.c, sp.expand(T.num.xreplace(sub)), dd, T.tag))
    return out

# ------------------------------------------------------------------ gamma ratios
def gr(n, a):
    """Gamma(n + a eps)/Gamma(1 + a eps), n integer."""
    r = sp.Integer(1); z = a*eps
    if n >= 1:
        for i in range(1, n): r *= (i + z)
    else:
        for i in range(n, 1): r /= (i + z)
    return r
def gshift(n, z):
    r = sp.Integer(1)
    if n >= 1:
        for i in range(1, n): r *= (i + z)
    else:
        for i in range(n, 1): r /= (i + z)
    return r
F1 = 1 - z2*eps**2/2            # e^{eps gE} Gamma(1+eps)Gamma(1-eps)^2/Gamma(1-2eps) to O(eps^2)
NORM = 1 - z2*eps**2/2          # e^{eps gE}/Gamma(1-eps)
EORD = 3                        # every eps-rational factor is replaced by its Laurent polynomial to eps^EORD
@functools.lru_cache(maxsize=None)
def lser(f):
    """Laurent polynomial of an eps-rational factor to eps^EORD."""
    f = sp.sympify(f)
    if not f.has(eps): return f
    return sp.expand(sp.series(f, eps, 0, EORD + 1).removeO())
def etrunc(e):
    """drop eps^k with k > EORD from an expanded Laurent polynomial."""
    e = sp.expand(e)
    if not e.has(eps): return e
    return sp.Add(*[t for t in sp.Add.make_args(e) if _edeg(t) <= EORD])
def _edeg(t):
    for f in sp.Mul.make_args(t):
        if f == eps: return 1
        if f.is_Pow and f.base == eps: return int(f.exp)
    return 0

# ------------------------------------------------------------------ one-loop d-dim bubble
@functools.lru_cache(maxsize=None)
def _box(i, j, k_, m):
    f = uq**i * up**j * uw**k_
    for _ in range(m):
        f = sp.expand(qq*sp.diff(f, uq, 2) + 2*qp*sp.diff(f, uq, up) + pp*sp.diff(f, up, 2)
                      + 4*uq*sp.diff(f, uq, uw) + 4*up*sp.diff(f, up, uw) + 4*uw*sp.diff(f, uw, 2) + 8*sp.diff(f, uw))
    den = 2**m * sp.factorial(m)
    for r_ in range(m): den *= (4 + 2*r_)
    return f/den

@functools.lru_cache(maxsize=None)
def _radhat(n1, n2, mm, rx, A, B, cm):
    return lser(sp.factor(_radial_exact(n1, n2, mm, rx, A, B)*_hatf(cm)))
@functools.lru_cache(maxsize=None)
def _radial_exact(n1, n2, mm, rx, A, B):
    """coefficient of (-E^2)^{2+mm-n1-n2-eps} (units F1) for <w^A hw^B> x^rx with A+B = mm."""
    N = n1 + n2
    c = sp.rf(2, A) * sp.rf(nh/2, B) / sp.rf(d/2, mm)
    pref = (-1)**(N + mm) / (sp.factorial(n1 - 1)*sp.factorial(n2 - 1))
    g1 = sp.Integer(1)
    for i in range(mm): g1 *= (2 - eps + i)
    val = pref*g1*gr(N - mm - 2, 1)*gr(n2 + rx + 2 + mm - N, -1)*gr(n1 + 2 + mm - N, -1)/gr(n1 + n2 + rx + 4 + 2*mm - 2*N, -2)
    return sp.factor(c*val)

@functools.lru_cache(maxsize=None)
def _hatf(cm):
    hat = sp.factorial2(2*cm - 1) if cm > 0 else sp.Integer(1)
    for r_ in range(cm): hat = hat/(nh + 2*r_)
    return hat            # combined with rf(nh/2, B) in _radial the 1/nh cancels; kept exact here
def bubble(num, n1, n2, a, b):
    """int [e^{eps gE} d^d r/(i pi^{d/2})] num / ((r^2)^n1 ((r+E)^2)^n2), E = a q + b p (q d-dim, p 4D).
    num: polynomial in qr, pr, rr, Hqr, Hrr (and constants).  Returns dict e -> coeff, meaning
    coeff * (-E^2)^{e - eps} * F1."""
    if n1 <= 0 or n2 <= 0:
        return {}
    Eq_ = a*qq + b*qp; Ep_ = a*qp + b*pp; EE = a*a*qq + 2*a*b*qp + b*b*pp
    sub = {qr: uq - xF*Eq_, rp: up - xF*Ep_, rr: uw - 2*xF*(a*uq + b*up) + xF**2*EE,
           Hqr: hu - xF*a*Hqq, Hrr: hw - 2*xF*a*hu + xF**2*a*a*Hqq}
    sh = sp.expand(sp.sympify(num).xreplace(sub))
    if sh == 0: return {}
    P = sp.Poly(sh, uq, up, uw, hu, hw, xF)
    out = {}
    for (i, j, k_, m, n, rx), c in P.terms():
        if (i + j) % 2 or m % 2: continue
        mb = (i + j)//2 + k_
        bar = _box(i, j, k_, mb)
        cm = m//2
        hat = _hatf(cm) * Hqq**cm
        B = cm + n
        mm = mb + B
        e = 2 + mm - n1 - n2
        out[e] = out.get(e, 0) + c*bar*Hqq**cm*_radhat(n1, n2, mm, rx, mb, B, cm)
    out = {e: etrunc(v) for e, v in out.items()}
    return {e: v for e, v in out.items() if v != 0}

# ------------------------------------------------------------------ outer 4D integral at fixed mode mass
def outer_acc(acc, poly, c, j, mult=1):
    """accumulate int d^D qbar/(i pi^{D/2}) poly(qq,pq,pp) M^{-c - j eps} into acc[(R, i, c, j)] (pp kept in coef)."""
    poly = sp.expand(poly)
    if poly == 0: return
    P = sp.Poly(poly, qq, qp)
    for (R, k_), co in P.terms():
        if k_ % 2: continue
        i = k_//2
        key = (R + i, i, c, j)
        acc[key] = acc.get(key, 0) + mult*co*pp**i

@functools.lru_cache(maxsize=None)
def _outer_val(R, i, c, j):
    D = 4 - 2*dl
    ang = sp.factorial2(2*i - 1) if i > 0 else sp.Integer(1)
    for r_ in range(i): ang = ang/(D + 2*r_)
    val = (-1)**R * ang
    for r_ in range(R): val *= (2 - dl + r_)
    val *= gshift(c - R - 2, j*eps + dl)/gshift(c, j*eps)
    if j == 0:
        s = sp.series(val, dl, 0, 1).removeO()
        return sp.factor(s.coeff(dl, 0)), sp.factor(s.coeff(dl, -1))
    return lser(sp.factor(val.subs(dl, 0))), sp.Integer(0)

def outer_eval(acc):
    """returns (finite at delta->0, residue of the delta pole)."""
    fin = 0; res = 0
    for (R, i, c, j), co in acc.items():
        f0, r0 = _outer_val(R, i, c, j)
        fin += co*f0; res += co*r0
    return etrunc(fin), etrunc(res)

def resid(co):
    """residue of the simple eps pole (expressions are Laurent polynomials in eps)."""
    co = sp.expand(co)
    assert co.coeff(eps, -2) == 0
    return co.coeff(eps, -1)

# ------------------------------------------------------------------ hard region of a routed term list
def taylor_den(base, X, Y, n, order):
    """(base + t X + t^2 Y)^(-n) to t^order: list of (poly in t, extra power j) meaning base^(-n-j)."""
    out = []
    for jj in range(order + 1):
        c = sp.binomial(-n, jj)
        pj = sp.expand((tt*X + tt**2*Y)**jj)
        pj = sum(pj.coeff(tt, q_)*tt**q_ for q_ in range(order + 1))
        if pj != 0: out.append((c*pj, jj))
    return out

def classify(T):
    outer, inner = [], []
    for m, pw in T.dens.items():
        if m[1] == 0: outer.append((m, pw))
        else: inner.append((m, pw))
    return outer, inner

def r_degree_split(e, dmin):
    """split a polynomial into the part of inner-momentum degree >= dmin and the rest."""
    e = sp.expand(e); hi = []; lo = []
    for t in sp.Add.make_args(e):
        dg = 0
        for f in sp.Mul.make_args(t):
            b, x = (f.base, int(f.exp)) if f.is_Pow else (f, 1)
            if b in (qr, rp, Hqr): dg += x
            elif b in (rr, Hrr): dg += 2*x
        (hi if dg >= dmin else lo).append(t)
    return sp.Add(*hi), sp.Add(*lo)

def uv_residue(num, n1, n2, a):
    """residue of the UV pole of int num/((r^2)^n1 ((r + a q)^2)^n2): degree -4 part of the large-r expansion,
    d-dim angular average (bar and hat parts), eps -> 0.  A polynomial in qq, pq, pp, Hqq."""
    num = sp.expand(num)
    if num == 0: return sp.Integer(0)
    X1 = 2*a*(qr + Hqr); X0 = a*a*(qq + Hqq)
    res = 0
    def rdeg(t):
        dg = 0
        for f in sp.Mul.make_args(t):
            b, x = (f.base, int(f.exp)) if f.is_Pow else (f, 1)
            if b in (qr, rp, Hqr): dg += x
            elif b in (rr, Hrr): dg += 2*x
        return dg
    terms = {}
    for t in sp.Add.make_args(num):
        terms.setdefault(rdeg(t), []).append(t)
    for D0, ts in terms.items():
        part = sp.Add(*ts)
        for j in range(0, 3*(n1 + n2) + 4):
            # X^j = sum_i binom(j,i) X1^i X0^(j-i) ; degree D0 + i - 2(n1+n2+j) = -4
            i = 2*(n1 + n2 + j) - 4 - D0
            if i < 0 or i > j: continue
            g = sp.expand(sp.binomial(-n2, j)*sp.binomial(j, i)*X1**i*X0**(j - i)*part)
            # g/(r^2)^(n1+n2+j) with g of degree 2(n1+n2+j)-4: average over directions
            g = g.xreplace({qr: uq, rp: up, rr: uw, Hqr: hu, Hrr: hw})
            if g == 0: continue
            P = sp.Poly(g, uq, up, uw, hu, hw)
            for (i1, j1, k1, m1, n_), c in P.terms():
                if (i1 + j1) % 2 or m1 % 2: continue
                mb = (i1 + j1)//2 + k1; cm = m1//2; B = cm + n_
                av = _box(i1, j1, k1, mb)*_hatf(cm)*Hqq**cm*sp.rf(2, mb)*sp.rf(nh/2, B)/sp.rf(d/2, mb + B)
                res += c*sp.limit(sp.factor(av/(Hqq**cm)), eps, 0)*Hqq**cm if cm else c*sp.limit(av, eps, 0)
    # eps-dependent coefficients (tensor projectors of the subgraph) are taken at eps = 0: MS pole of the product
    return sp.expand(sp.expand(res).subs(eps, 0))

def hard(terms, order, collect=None):
    """Hard region.  Returns dict with 'c1' (two-loop, inner loop exact, times F1), 'c0ct' (minus pole of the
    inner loop: the forest counterterm), 'c0one' (pure one-loop terms, no inner lines), delta residues."""
    acc1, acc0, acc00 = {}, {}, {}
    for T in terms:
        outer, inner = classify(T)
        # p -> t p in numerator
        num = sp.expand(T.num.xreplace({qp: tt*qp, rp: tt*rp, pp: tt**2*pp}))
        # outer lines: (cq q + cp p)^2 = q^2 + 2 cq cp t qp + cp^2 t^2 pp, q^2 = -M
        facs = [[(sp.Integer(1), 0, None)]]
        nout = 0
        for m, pw in outer:
            cq, _, cp = m
            assert abs(cq) == 1
            lst = taylor_den(1, 2*cq*cp*qp, cp*cp*pp, pw, order)   # in units of q^2
            facs.append([(pl, pw + jj, 'out') for pl, jj in lst])
        inner_n = []
        for m, pw in inner:
            cq, cr, cp = m
            if cr < 0: cq, cr, cp = -cq, -cr, -cp
            assert cr == 1
            # (r + cq q + cp p)^2 = (r+cq q)^2 + 2 t cp (rp + cq qp) + t^2 cp^2 pp
            lst = taylor_den(1, 2*cp*(rp + cq*qp), cp*cp*pp, pw, order)
            facs.append([(pl, pw + jj, ('in', cq)) for pl, jj in lst])
        for combo in itertools.product(*facs):
            pl = num
            nq = 0; ins = {}
            for f in combo:
                pl = pl*f[0]
                if f[2] == 'out': nq += f[1]
                elif f[2] is not None: ins[f[2][1]] = ins.get(f[2][1], 0) + f[1]
            pl = sp.expand(pl).coeff(tt, order)
            if pl == 0: continue
            pl = sp.expand(T.c*pl)
            sgn = (-1)**nq                       # (q^2)^-nq = (-1)^nq M^-nq
            if not ins:
                outer_acc(acc00, pl.xreplace({Hqq: -1}), nq, 0, sgn)
                continue
            als = sorted(ins)
            if len(als) == 1:
                continue                         # scaleless inner loop
            assert len(als) == 2, als
            a1, a2 = als
            n1, n2 = ins[a1], ins[a2]
            # shift r -> r - a1 q
            sub = {rr: rr - 2*a1*qr + a1*a1*qq, qr: qr - a1*qq, rp: rp - a1*qp,
                   Hrr: Hrr - 2*a1*Hqr + a1*a1*Hqq, Hqr: Hqr - a1*Hqq}
            pl2 = sp.expand(pl.xreplace(sub))
            a = a2 - a1
            assert abs(a) == 1
            # two-loop term: inner loop exact in eps
            for e, co in bubble(pl2, n1, n2, a, 0).items():
                outer_acc(acc1, sp.expand(co.xreplace({Hqq: -1})), nq - e, 1, sgn)
            # forest counterterm: minus the UV pole of the inner loop (large-r expansion; IR poles of the
            # hard region are not subtracted)
            res = uv_residue(pl2, n1, n2, a)
            if res != 0:
                outer_acc(acc0, sp.expand(-res.xreplace({Hqq: -1})/eps), nq, 0, sgn)
    c1, r1 = outer_eval(acc1); c0, r0 = outer_eval(acc0); c00, r00 = outer_eval(acc00)
    return {'c1': sp.expand(c1*F1), 'c0ct': c0, 'c0one': c00, 'dres': (r1, r0, r00)}

# ------------------------------------------------------------------ soft regions
def soft_regions(terms, order):
    """All soft regions of a routed term list: for each shift r -> r - alpha q making >= 2 inner lines with
    distinct p-offsets soft, lambda-expand (r, p ~ lambda) to lambda^order, soft bubble at external p
    (exact in eps), hard factor by the outer 4D fixed-mode integral.  Returns dict alpha -> (value, info)
    with value in units F1 (-p^2)^{-eps}, and the list of (alpha, soft lines)."""
    regions = {}
    for T in terms:
        outer, inner = classify(T)
        norm_in = []
        for m, pw in inner:
            cq, cr, cp = m
            if cr < 0: cq, cr, cp = -cq, -cr, -cp
            norm_in.append((cq, cp, pw))
        for al in sorted(set(x[0] for x in norm_in)):
            soft = [x for x in norm_in if x[0] == al]
            if len(set(x[1] for x in soft)) < 2:
                continue
            regions.setdefault(al, []).append((T, outer, norm_in))
    result = {}
    for al, lst in regions.items():
        acc = {}
        accl = {}
        for T, outer, norm_in in lst:
            # shift r -> r - al q ; then r, p ~ lambda
            sub = {rr: rr - 2*al*qr + al*al*qq, qr: qr - al*qq, rp: rp - al*qp,
                   Hrr: Hrr - 2*al*Hqr + al*al*Hqq, Hqr: Hqr - al*Hqq}
            num = sp.expand(T.c*T.num.xreplace(sub))
            num = sp.expand(num.xreplace({qr: lam*qr, rp: lam**2*rp, rr: lam**2*rr, qp: lam*qp, pp: lam**2*pp,
                                          Hrr: lam**2*Hrr, Hqr: lam*Hqr}))
            soft = {}; nsoft = 0
            K = order + 2*sum(x[2] for x in norm_in if x[0] == al) - 4
            if K < 0:
                continue
            def trunc(e):
                e = sp.expand(e)
                return sum(e.coeff(lam, k_)*lam**k_ for k_ in range(K + 1))
            hardf = {0: sp.Integer(1)}
            def mult(hardf, facs):
                new = {}
                for n0, h0 in hardf.items():
                    for f0, n_ in facs:
                        new[n0 + n_] = new.get(n0 + n_, 0) + trunc(h0*f0)
                return new
            # hard lines: outer (cq q + cp p)^2 ; inner (r + (c-al) q + cp p)^2 with c != al
            for m, pw in outer:
                cq, _, cp = m
                X = 2*cq*cp*qp; Y = cp*cp*pp
                hardf = mult(hardf, [(pl.xreplace({tt: lam}), pw + jj) for pl, jj in taylor_den(1, X, Y, pw, K)])
            for (c, cp, pw) in norm_in:
                if c == al:
                    soft[cp] = soft.get(cp, 0) + pw; nsoft += pw
                else:
                    a = c - al
                    assert abs(a) == 1
                    # (a q + lam (r + cp p))^2 = a^2 q^2 + 2 a lam (qr + cp qp + Hqr) + lam^2 (rr + 2cp rp + cp^2 pp + Hrr)
                    X = 2*a*(qr + cp*qp + Hqr); Y = rr + 2*cp*rp + cp*cp*pp + Hrr
                    hardf = mult(hardf, [(pl.xreplace({tt: lam}), pw + jj) for pl, jj in taylor_den(1, X, Y, pw, K)])
            # total lambda power: 4 - 2 nsoft + deg(num) + deg(hard); keep order-2 <= tot <= order (tot < order must vanish)
            bs = sorted(soft)
            b1, b2 = bs
            n1, n2 = soft[b1], soft[b2]
            numk = {k_: num.coeff(lam, k_) for k_ in range(K + 1)}
            for nq, h0 in hardf.items():
                hk = {k_: h0.coeff(lam, k_) for k_ in range(K + 1)}
                for kpow in range(max(0, K - 2), K + 1):
                    co = sp.expand(sum(numk[a_]*hk[kpow - a_] for a_ in range(kpow + 1)))
                    if co == 0: continue
                    tot = 4 - 2*nsoft + kpow
                    co2 = sp.expand(co.xreplace({rr: rr - 2*b1*rp + b1*b1*pp, qr: qr - b1*qp, rp: rp - b1*pp}))
                    bub = bubble(co2, n1, n2, 0, b2 - b1)
                    for e, v in bub.items():
                        # (-E^2)^{e-eps} = (-pp)^e (-p^2)^{-eps}; hard factor (q^2)^-nq = (-1)^nq M^-nq
                        v = sp.expand(v.xreplace({Hqq: -1})*(-pp)**e*(-1)**nq)
                        outer_acc(acc if tot == order else accl.setdefault(tot, {}), v, nq, 0)
        val, res = outer_eval(acc)
        lowest = {tot: outer_eval(a_) for tot, a_ in accl.items()}
        result[al] = (sp.expand(val*F1), res, lowest)
    return result

# ------------------------------------------------------------------ direct one-loop d-dim (finite CT graphs)
def direct_oneloop(terms):
    """terms in graph basis with only k as loop momentum; returns value in units F1 (-p^2)^{-eps},
    as polynomial in pp^e (negative powers allowed)."""
    tot = 0
    for T in terms:
        sub = {_sym('kk'): rr, _sym('kp'): rp, _sym('Hkk'): Hrr}
        num = sp.expand(T.c*T.num.xreplace(sub))
        soft = {}
        for m, pw in T.dens.items():
            ck, cl, cp = m
            assert cl == 0 and abs(ck) == 1
            if ck < 0: cp = -cp
            soft[cp] = soft.get(cp, 0) + pw
        bs = sorted(soft)
        if len(bs) == 1: continue
        b1, b2 = bs
        num = sp.expand(num.xreplace({rr: rr - 2*b1*rp + b1*b1*pp, rp: rp - b1*pp}))
        for e, v in bubble(num, soft[b1], soft[b2], 0, b2 - b1).items():
            tot += v*(-pp)**e
    return sp.expand(tot*F1)

# ------------------------------------------------------------------ series helpers
@functools.lru_cache(maxsize=None)
def _lser(f, n):
    return sp.expand(sp.series(f, eps, 0, n + 1).removeO())
def ser(e, n=0):
    """Laurent expansion in eps to O(eps^n), term by term (eps-dependent factors cached)."""
    e = sp.expand(e)
    out = 0
    for term in sp.Add.make_args(e):
        c, f = term.as_independent(eps, as_Add=False)
        out += c*(_lser(f, n) if f != 1 else 1)
    out = sp.expand(out)
    return sum(out.coeff(eps, k)*eps**k for k in range(-4, n + 1))
def with_log(e, nloops=1, n=0):
    """multiply by (-p^2)^{-nloops eps} = exp(-nloops eps L) and expand."""
    ex = sum((-nloops*eps*Lp)**k/sp.factorial(k) for k in range(0, n + 5))
    return ser(sp.expand(ser(e, n + 4)*ex), n)
def nice(e):
    return sp.collect(sp.expand(e), [eps, Lp], sp.factor)
def pole(e):
    return sp.factor(ser(e*eps).coeff(eps, 0)) if e != 0 else 0
