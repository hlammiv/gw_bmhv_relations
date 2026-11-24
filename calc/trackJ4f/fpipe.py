"""Track J4f: FORM + Forcer pipeline for open-line Ward-violation terms (rule hard region at d-dim external q,
direct d-dim evaluation at four-dimensional p, counterterm values, soft-region factors).

Conventions are those of calc/trackJ4d (Minkowski, d = 4 - 2ep, measure e^{ep gE} d^dk/(i pi^{d/2}) per loop,
vertex i gbar^a, fermion i kbar-slash/k^2 = -i kbar-slash/(-k^2), photon i gbar/(-k^2) + i(1-xi) kbar kbar/(-k^2)^2,
loop factor i, Ward site -i vhat^2 gbar^mu/(v^2)^2: direct  i gbar/(-v^2) + i vbar^2 gbar/(-v^2)^2,
rule (vhat^2 = -s) i gbar/(-q^2)^2 times s.  Kinetic counterterm i c kbar-slash, vertex counterterm i c gbar^a,
missing vertex -i c gbar^mu, bare current gbar^mu.  Projections P1 = tr[gbar_mu X^mu]/(16 i) = x + y/4,
P2 = tr[pbar-slash p_mu X^mu]/(4 i pbar^2) = x + y; self-energy blob B = i c pbar-slash: c = tr[pbar-slash B]/(4 i pbar^2).
Traces without P_R (gamma5 parts vanish after integration), as in calc/trackJ4d.

Translation to Forcer (Euclidean, measure e^{ep gE} d^dk_E/pi^{d/2} = the Minkowski measure above): every
denominator (-M^2) -> M_E^2, every Minkowski bar dot product -> minus the Euclidean one; nothing else.
Forcer is run at Q_E^2 = 1; the Q dependence is restored by homogeneity:
  direct:  dimensionless projections, times (-p^2)^{-L ep}  ->  exp(-L ep Lp), Lp = ln(-p^2);
  rule:    the inner part (all loops but the one through the site) is  I(q) = sum_a C_a r^a (q_E^2)^{w - L_in ep},
           r = qbar^2/q^2; with the site factor s the outer 4D integral at fixed s = -qhat^2 gives
           c_{L_in} = sum_a C_a (a+1)!/prod_{k=1}^{a+2}(k + L_in ep)  (w = -3 is checked),
           and the lemma  x = e^{ep gE}/Gamma(1-ep) sum_j (-c_j/(1+j)).
"""
import os, sys, re, json, subprocess, itertools, hashlib, time
from collections import defaultdict
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mom

FW = os.path.join(HERE, 'fw')
os.makedirs(FW, exist_ok=True)
FORM = os.environ.get('J4F_FORM', os.path.expanduser('~/opt/form/bin/form'))
FORCER = os.environ.get('J4F_FORCER', os.path.expanduser('~/opt/src/forcer'))
HDRF = os.environ.get('J4F_HDR', os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt'))
HDR = [h for h in open(HDRF).read().split('\n') if h.strip()]
if os.environ.get('J4F_WORKSPACE'):
    HDR = [('#: WorkSpace %s' % os.environ['J4F_WORKSPACE']) if h.startswith('#: WorkSpace') else h for h in HDR]
CACHE = os.environ.get('J4F_CACHE', os.path.join(FW, 'cache'))
XI1 = bool(os.environ.get('J4F_XI1'))      # Feynman gauge only (gx = 0): drop the gauge parts in FORM
os.makedirs(CACHE, exist_ok=True)

ep, xi, Lp = sp.symbols('ep xi L')
gx = sp.Symbol('gx')
rr = sp.Symbol('rr')
Z = {k: sp.Symbol('z%d' % k) for k in range(2, 8)}
I = sp.I


def say(*a):
    print(*a, flush=True)


# =================================================================== terms
class Term:
    """items: tuple of item tuples in matrix order (outgoing end first):
         ('V', ph)  photon vertex;  ('VC', ph, c)  vertex counterterm;  ('KC', c)  kinetic counterterm;
         ('MV', c)  missing vertex (current);  ('G',)  bare current;  ('JV',)  zero-momentum photon vertex
         (external photon of a vertex blob, index mu);
       photons: dict ph -> (ia, ib), ia < ib, momentum k_ph flowing from ib to ia;
       site: internal segment index (segment s between items s and s+1) or None;
       coef: sympy factor (product of counterterm values)."""
    def __init__(self, items, photons, site=None, coef=1, name=''):
        self.items = tuple(items); self.photons = dict(photons); self.site = site
        self.coef = sp.sympify(coef); self.name = name

    @property
    def n(self):
        return len(self.items)

    def key(self):
        """canonical string (photon labels renumbered by first appearance)."""
        lab = {}
        it = []
        for x in self.items:
            if x[0] in ('V', 'VC'):
                if x[1] not in lab: lab[x[1]] = len(lab)
                it.append((x[0], lab[x[1]]) + tuple(str(y) for y in x[2:]))
            else:
                it.append(tuple(str(y) for y in x))
        ph = sorted((lab[p], ab) for p, ab in self.photons.items())
        return repr((tuple(it), tuple(ph), self.site))

    def crossing(self, s):
        return [p for p, (a, b) in self.photons.items() if a <= s < b]

    def __repr__(self):
        return 'Term(%s %s site=%s coef=%s)' % (self.name, self.key(), self.site, self.coef)


def chord_diagrams(nph):
    """1PI open-line chord diagrams with nph photons: list of Terms (no site)."""
    out = []
    def matchings(pts):
        if not pts:
            yield []; return
        a = pts[0]
        for i in range(1, len(pts)):
            for m in matchings(pts[1:i] + pts[i + 1:]):
                yield [(a, pts[i])] + m
    for m in matchings(list(range(2*nph))):
        ok = all(any(a <= s < b for a, b in m) for s in range(2*nph - 1))
        if not ok: continue
        items = [None]*(2*nph); phot = {}
        for k, (a, b) in enumerate(sorted(m)):
            items[a] = ('V', 'k%d' % k); items[b] = ('V', 'k%d' % k); phot['k%d' % k] = (a, b)
        out.append(Term(items, phot))
    return out


def with_site(T, s, name=None):
    return Term(T.items, T.photons, s, T.coef, name or T.name)


# =================================================================== subgraphs, forests, regions
def _ph_at(T, i):
    x = T.items[i]
    return x[1] if x[0] in ('V', 'VC') else None


def subgraphs(T, avoid_site=True, proper=True):
    """divergent 1PI subgraphs: item ranges (a, b, kind, ext_ph) with kind 'SE' or 'VX'."""
    out = []
    n = T.n
    for a in range(n):
        for b in range(a + 1, n):
            if proper and a == 0 and b == n - 1: continue
            rng = range(a, b + 1)
            if any(T.items[i][0] in ('MV', 'G') for i in rng): continue
            if avoid_site and T.site is not None and a <= T.site < b: continue
            internal = []; ext = []
            for i in rng:
                if T.items[i][0] == 'JV':          # external zero-momentum photon of a vertex blob
                    ext.append('JV'); continue
                ph = _ph_at(T, i)
                if ph is None: continue
                ia, ib = T.photons[ph]
                if a <= ia and ib <= b:
                    if ph not in internal: internal.append(ph)
                else:
                    ext.append(ph)
            if not internal or len(ext) > 1: continue
            if not all(any(T.photons[ph][0] <= s < T.photons[ph][1] for ph in internal) for s in range(a, b)):
                continue
            out.append((a, b, 'VX' if ext else 'SE', ext[0] if ext else None))
    return out


def disjoint_sets(subs):
    """all sets of pairwise item-disjoint subgraphs (including the empty set)."""
    res = [[]]
    def rec(start, cur):
        for i in range(start, len(subs)):
            a, b = subs[i][0], subs[i][1]
            if all(b < c0 or d0 < a for (c0, d0, *_r) in cur):
                nxt = cur + [subs[i]]
                res.append(nxt); rec(i + 1, nxt)
    rec(0, [])
    return res


def blob(T, sg):
    """the subgraph sg = (a, b, kind, ext) of T as a standalone term (vertex blob: external photon vertex -> JV)."""
    a, b, kind, ext = sg
    items = []
    for i in range(a, b + 1):
        x = T.items[i]
        if kind == 'VX' and _ph_at(T, i) == ext:
            items.append(('JV',))
        else:
            items.append(x)
    phot = {p: (ia - a, ib - a) for p, (ia, ib) in T.photons.items() if a <= ia and ib <= b}
    coef = sp.Integer(1)
    for x in items:
        if x[0] in ('KC', 'MV', 'VC'): coef *= sp.sympify(x[-1])
    return Term(items, phot, None, coef, 'blob')


def contract(T, M, kvals):
    """reduced term T/M: each subgraph replaced by KC (SE) or VC (vertex) with value -c_pole (kvals: key -> value)."""
    M = sorted(M)
    items = []; idxmap = {}; coef = sp.sympify(T.coef)
    i = 0; mi = 0
    while i < T.n:
        if mi < len(M) and M[mi][0] == i:
            a, b, kind, ext = M[mi]
            bl = blob(T, M[mi])
            kv = kvals[bl.key()]                 # c_pole of the blob with UNIT item coefficients
            # remove the blob's own item coefficients from T.coef, insert -c_pole times them
            for x in bl.items:
                if x[0] in ('KC', 'MV', 'VC'): coef = coef/sp.sympify(x[-1])
            coef = coef*(-kv)*bl.coef
            if kind == 'SE': items.append(('KC', 1))
            elif ext == 'JV': items.append(('JV',))        # vertex counterterm at the external photon: i c gbar^mu
            else: items.append(('VC', ext, 1))
            for j in range(a, b + 1): idxmap[j] = len(items) - 1
            i = b + 1; mi += 1
        else:
            idxmap[i] = len(items); items.append(T.items[i]); i += 1
    phot = {}
    for p, (ia, ib) in T.photons.items():
        ja, jb = idxmap[ia], idxmap[ib]
        if ja == jb: continue                    # internal to a contracted subgraph
        phot[p] = (ja, jb)
    site = None
    if T.site is not None:
        site = idxmap[T.site]                     # segment s lies between items s, s+1: map left item
        assert idxmap[T.site + 1] == site + 1
    return Term(items, phot, site, sp.expand(coef), T.name)


def soft_regions(T):
    """leading soft regions of a rule-mode term: proper 1PI self-energy item ranges [a, b] containing the site."""
    out = []
    for (a, b, kind, ext) in subgraphs(T, avoid_site=False, proper=True):
        if kind != 'SE': continue
        if not (a <= T.site < b): continue
        out.append((a, b))
    return out


def hard_part(T, a, b):
    items = list(T.items[a:b + 1])
    phot = {p: (ia - a, ib - a) for p, (ia, ib) in T.photons.items() if a <= ia and ib <= b}
    coef = sp.Integer(1)
    for x in items:
        if x[0] in ('KC', 'MV', 'VC'): coef *= sp.sympify(x[-1])
    return Term(items, phot, T.site - a, coef, T.name + '_H')


def soft_part(T, a, b):
    items = list(T.items[:a]) + [('G',)] + list(T.items[b + 1:])
    sh = b - a
    phot = {}
    for p, (ia, ib) in T.photons.items():
        if a <= ia and ib <= b: continue
        phot[p] = (ia if ia < a else ia - sh, ib if ib < a else ib - sh)
    coef = sp.Integer(1)
    for x in items:
        if x[0] in ('KC', 'MV', 'VC'): coef *= sp.sympify(x[-1])
    return Term(items, phot, None, coef, T.name + '_S')


# =================================================================== momenta and Forcer graph
def momenta(T, mode):
    """returns (loopnames, seg_mom, ph_mom); momenta are dicts name -> int over loop momenta and 'Q'.
    direct: loop momenta = photon momenta, Q = p.  rule: segment `site` carries Q (= q), p = 0; one crossing
    photon c is eliminated, k_c = -Q - sum(other crossing)."""
    phs = sorted(T.photons)
    phm = {p: {p: 1} for p in phs}
    if mode == 'rule':
        cr = T.crossing(T.site)
        c = sorted(cr)[0]
        m = {'Q': -1}
        for p in cr:
            if p != c: m[p] = m.get(p, 0) - 1
        phm[c] = m
    def add(a, b, s=1):
        o = dict(a)
        for k, v in b.items():
            o[k] = o.get(k, 0) + s*v
        return {k: v for k, v in o.items() if v}
    seg = []
    for s in range(T.n - 1):
        m = {'Q': 1} if mode == 'direct' else {}
        for p in T.crossing(s):
            m = add(m, phm[p], -1)
        seg.append(m)
    if mode == 'rule':
        assert seg[T.site] == {'Q': 1}, (seg[T.site], T)
    loops = [p for p in phs if any(p in m for m in list(phm.values()))]
    loops = [p for p in loops if not (mode == 'rule' and p == sorted(T.crossing(T.site))[0])]
    return loops, seg, phm


def forcer_graph(T, mode, seg, phm, loops):
    """edges: list of dict(kind, ref, mom, u, v); returns (labels per original edge (None = outer/removed),
    vx strings, label momenta) or None if the inner part is scaleless."""
    edges = []
    for s in range(T.n - 1):
        edges.append(dict(kind='f', ref=s, mom=seg[s], u=s + 1, v=s))      # flows from item s+1 to item s
    for p, (ia, ib) in T.photons.items():
        edges.append(dict(kind='g', ref=p, mom=phm[p], u=ib, v=ia))
    ext = defaultdict(int)                       # vertex -> +1 Q in, -1 Q out
    if mode == 'direct':
        ext[T.n - 1] += 1; ext[0] -= 1
    keep = []
    for e in edges:
        if mode == 'rule' and e['kind'] == 'f' and e['ref'] == T.site:
            ext[e['v']] += 1; ext[e['u']] -= 1          # Q flows in at v (it arrived along the site), out at u
            continue
        keep.append(e)
    # union-find for contractions of outer lines (momentum = +-Q only)
    par = list(range(T.n))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    inner = []
    for e in keep:
        if set(e['mom']) <= {'Q'}:
            if mode == 'direct':
                inner.append(e)
            else:
                par[f(e['u'])] = f(e['v'])
        else:
            inner.append(e)
    if not inner:
        return [], [], {}, {}
    E = [dict(e, u=f(e['u']), v=f(e['v'])) for e in inner]
    ex = defaultdict(int)
    for v_, q in ext.items(): ex[f(v_)] += q
    ex = {k: v for k, v in ex.items() if v}
    if mode == 'rule' and not ex:
        return None                               # q-independent inner part: scaleless
    for e in E:
        if e['u'] == e['v']:
            raise ValueError('tadpole edge %s' % e)
    # merge 2-valent vertices (lines with equal momenta)
    groups = [[i] for i in range(len(E))]          # edge groups -> one Forcer line
    gu = [E[i]['u'] for i in range(len(E))]; gv = [E[i]['v'] for i in range(len(E))]
    gm = [dict(E[i]['mom']) for i in range(len(E))]
    def neg(m): return {k: -v for k, v in m.items()}
    changed = True
    while changed:
        changed = False
        deg = defaultdict(list)
        for gi in range(len(groups)):
            if groups[gi] is None: continue
            deg[gu[gi]].append(gi); deg[gv[gi]].append(gi)
        for vtx, gl in deg.items():
            if len(gl) == 2 and vtx not in ex and gl[0] != gl[1]:
                g1, g2 = gl
                # orient g1 into vtx, g2 out of vtx
                if gv[g1] != vtx:
                    gu[g1], gv[g1] = gv[g1], gu[g1]; gm[g1] = neg(gm[g1])
                if gu[g2] != vtx:
                    gu[g2], gv[g2] = gv[g2], gu[g2]; gm[g2] = neg(gm[g2])
                assert gm[g1] == gm[g2], (gm[g1], gm[g2], T)
                gv[g1] = gv[g2]; groups[g1] = groups[g1] + groups[g2]; groups[g2] = None
                changed = True
                break
    lab = {}; labmom = {}; vxs = defaultdict(list); k = 0
    for gi, g in enumerate(groups):
        if g is None: continue
        k += 1; nm = 'p%d' % k
        labmom[nm] = gm[gi]
        for i in g:
            e = E[i]
            sgn = 1 if e['mom'] == gm[gi] else -1
            assert e['mom'] == (gm[gi] if sgn == 1 else neg(gm[gi]))
            lab[(e['kind'], e['ref'])] = (nm, sgn)
        vxs[gu[gi]].append('-' + nm); vxs[gv[gi]].append(nm)
    for v_, q in ex.items():
        vxs[v_].append('Q' if q > 0 else '-Q')
    for v_, l in vxs.items():
        if len(l) < 3: raise ValueError('vertex of degree < 3: %s %s' % (l, T))
    # check momentum conservation
    for v_, l in vxs.items():
        tot = defaultdict(int)
        for s_ in l:
            sg = -1 if s_[0] == '-' else 1; nm = s_.lstrip('-')
            mm = {'Q': 1} if nm == 'Q' else labmom[nm]
            for kk, vv in mm.items(): tot[kk] += sg*vv
        assert not any(tot.values()), (v_, l, dict(tot), T)
    vx = ['vx(%s)' % ','.join(l) for v_, l in sorted(vxs.items())]
    return lab, vx, labmom, ex


# =================================================================== FORM program
def _cmb(m, bar, ind=None, slash_line=None):
    parts = []
    for kk, c in sorted(m.items()):
        nm = 'qb' if kk == 'Q' else bar[kk]
        if slash_line is not None:
            parts.append('(%d)*g_(%d,%s)' % (c, slash_line, nm))
        elif ind is not None:
            parts.append('(%d)*%s(%s)' % (c, nm, ind))
    return '(' + '+'.join(parts) + ')'


def _bdot(m, bar):
    t = []
    for k1, c1 in sorted(m.items()):
        for k2, c2 in sorted(m.items()):
            t.append('(%d)*%s.%s' % (c1*c2, 'qb' if k1 == 'Q' else bar[k1], 'qb' if k2 == 'Q' else bar[k2]))
    return '(' + '+'.join(t) + ')'


def term_expr(T, mode, proj):
    """FORM integrand (numerator string times Euclidean denominators), its phase, the vx string and the
    loop-momentum labels.  proj: 'P1', 'P2' (current index contracted with p), 'SE' (self-energy blob)."""
    loops, seg, phm = momenta(T, mode)
    g = forcer_graph(T, mode, seg, phm, loops)
    if g is None: return None
    lab, vx, labmom, ex = g
    bar = {p: 'lb%d' % (i + 1) for i, p in enumerate(loops)}
    phase = sp.Integer(1)
    cur = 'mu' if proj == 'P1' else 'qb'
    f = ['g_(1,mu)' if proj == 'P1' else 'g_(1,qb)']
    den = []
    def dfac(kind, ref, n=1):
        if (kind, ref) in lab:
            nm = lab[(kind, ref)][0]
            return '/%s.%s' % (nm, nm) if n == 1 else '/%s.%s^%d' % (nm, nm, n)
        return ''
    phidx = {p: ('a%d' % (2*i + 1), 'a%d' % (2*i + 2)) for i, p in enumerate(sorted(T.photons))}
    for i, x in enumerate(T.items):
        k = x[0]
        if k in ('V', 'VC'):
            ia, ib = T.photons[x[1]]
            f.append('g_(1,%s)' % (phidx[x[1]][0] if i == ia else phidx[x[1]][1])); phase *= I
        elif k == 'KC':
            m = seg[i] if i < T.n - 1 else seg[i - 1]
            f.append(_cmb(m, bar, slash_line=1)); phase *= I
        elif k == 'MV':
            f.append('g_(1,%s)' % cur); phase *= -I
        elif k == 'G':
            f.append('g_(1,%s)' % cur)
        elif k == 'JV':
            f.append('g_(1,%s)' % cur); phase *= I
        else:
            raise ValueError(x)
        if i < T.n - 1:
            m = seg[i]
            if i == T.site:
                phase *= I
                if mode == 'rule':
                    f.append('g_(1,%s)' % cur)
                else:
                    d1 = dfac('f', i, 1); d2 = dfac('f', i, 2)
                    f.append('(g_(1,%s)%s + g_(1,%s)*%s%s)' % (cur, d1, cur, _bdot(m, bar), d2))
            else:
                f.append(_cmb(m, bar, slash_line=1)); phase *= -I
                d = dfac('f', i)
                if d: den.append('1' + d)
    for p, (ia, ib) in sorted(T.photons.items()):
        a1, a2 = phidx[p]
        m = phm[p]; phase *= I
        d1 = dfac('g', p, 1)
        if XI1:
            f.append('d_(%s,%s)%s' % (a1, a2, d1))
        else:
            f.append('(d_(%s,%s)%s + gx*%s*%s%s)' % (a1, a2, d1, _cmb(m, bar, ind=a1), _cmb(m, bar, ind=a2), dfac('g', p, 2)))
    phase *= I**len(T.photons)
    phase *= (1/(16*I)) if proj == 'P1' else (-1/(4*I))
    lm = {}
    for a, p in enumerate(loops, 1):
        hit = None
        for nm, mm in labmom.items():
            if mm == {p: 1}: hit = (nm, 1); break
            if mm == {p: -1}: hit = (nm, -1); break
        if hit is None: raise ValueError('loop momentum %s is not a line momentum: %s' % (p, labmom))
        lm[a] = hit
    return dict(expr='*'.join(f + den), phase=sp.nsimplify(phase), vx='*'.join(vx) if vx else '1', lm=lm,
                nin=len(loops), nall=len(T.photons))


def moment_code(nv, mode):
    o = []
    pr = mom.pair_names(nv)
    if mode == 'direct':
        for (a, b) in pr:
            o.append('id lb%d.lb%d = -(XX%d*XX%d + tb%d%d);' % (a, b, a, b, a, b))
        for a in range(1, nv + 1):
            o.append('id lb%d.qb = -XX%d;' % (a, a))
        o.append('id qb.qb = -1;')
        o.append('.sort')
        if nv:
            o.append('multiply ' + '*'.join('tb%d%d' % ab for ab in pr) + ';')
            o.append('id ' + '*'.join('tb%d%d^n%d%d?' % (a, b, a, b) for a, b in pr) + ' = BM(' +
                     ','.join('n%d%d-1' % ab for ab in pr) + ');')
            o.append('.sort')
            for (a, b) in pr:
                o.append('id T%d%d = LL%d%d - XX%d*XX%d;' % (a, b, a, b, a, b))
    else:
        for (a, b) in pr:
            o.append('id lb%d.lb%d = -(rr*ZZ%d*ZZ%d + ub%d%d);' % (a, b, a, b, a, b))
        for a in range(1, nv + 1):
            o.append('id lb%d.qb = -rr*ZZ%d;' % (a, a))
        o.append('id qb.qb = -rr;')
        o.append('.sort')
        if nv:
            o.append('multiply ' + '*'.join('ub%d%d' % ab for ab in pr) + ';')
            o.append('id ' + '*'.join('ub%d%d^n%d%d?' % (a, b, a, b) for a, b in pr) + ' = UM(' +
                     ','.join('n%d%d-1' % ab for ab in pr) + ');')
            o.append('.sort')
            for a in range(1, nv + 1):
                o.append('id ZZ%d = XX%d + sg*yy%d;' % (a, a, a))
            for (a, b) in pr:
                o.append('id U%d%d = T%d%d - yy%d*yy%d;' % (a, b, a, b, a, b))
            o.append('.sort')
            o.append('multiply ' + '*'.join('yy%d' % a for a in range(1, nv + 1)) + ';')
            o.append('id ' + '*'.join('yy%d^m%d?' % (a, a) for a in range(1, nv + 1)) + ' = YM(' +
                     ','.join('m%d-1' % a for a in range(1, nv + 1)) + ');')
            o.append('.sort')
            o.append('repeat id sg^2 = (1-rr)*rinv;')
            o.append('id sg = 0;')
            o.append('repeat id rr*rinv = 1;')
            o.append('.sort')
            for (a, b) in pr:
                o.append('id T%d%d = LL%d%d - XX%d*XX%d;' % (a, b, a, b, a, b))
    return o


def program(entries, mode, depth, tag, e0):
    """one FORM program for the projections of ONE term (shared graph e0)."""
    nv = e0['nin']
    o = list(HDR) + ['#include- forcer.h']
    o += ['V lb1,lb2,lb3,qb;',
          'S gx,rr,rinv,sg,VXD;',
          'S ' + ','.join('XX%d,ZZ%d,yy%d' % (a, a, a) for a in range(1, 4)) + ';',
          'S ' + ','.join('%s%d%d' % (s, a, b) for s in ('tb', 'ub', 'U', 'T', 'LL') for a, b in mom.pair_names(3)) + ';',
          'S ' + ','.join('n%d%d' % ab for ab in mom.pair_names(3)) + ',m1,m2,m3;',
          'I mu=4,' + ','.join('a%d=4' % i for i in range(1, 13)) + ';']
    if nv:
        o.append(mom.bm_direct(nv, 6) if mode == 'direct' else mom.bm_rule(nv, 6))
    for nm, e in entries:
        o.append('L %s = %s*VXD;' % (nm, e['expr']))
    o += ['trace4,1;', 'contract;', '.sort', 'PolyRatFun rat;']
    o += moment_code(nv, mode)
    o.append('.sort')
    for (a, b) in mom.pair_names(nv):
        (na, sa), (nb, sb) = e0['lm'][a], e0['lm'][b]
        o.append('id LL%d%d = (%d)*%s.%s;' % (a, b, sa*sb, na, nb))
    for a in range(1, nv + 1):
        na, sa = e0['lm'][a]
        o.append('id XX%d = (%d)*%s.Q;' % (a, sa, na))
    if nv:
        o += ['id VXD = %s;' % e0['vx'], '.sort', 'PolyRatFun;',
              '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep;', '.sort']
    else:
        o += ['id VXD = 1;', '.sort', 'PolyRatFun;', '.sort']
    for nm, e in entries:
        o.append('#write <%s_%s.res> "(%%E)", %s' % (tag, nm, nm))
    o.append('.end')
    return '\n'.join(o)


_LOC = {'ep': ep, 'gx': gx, 'rr': rr, **{z.name: z for z in Z.values()}}


def parse_res(txt):
    txt = txt.replace('\n', '').replace(' ', '').replace('^', '**')
    if 'rat(' in txt:
        txt = txt.replace('rat(', 'RAT(')
        return sp.expand(sp.sympify(txt, locals=dict(_LOC, RAT=lambda a, b: a/b)))
    return sp.expand(sp.sympify(txt, locals=_LOC))


def run_term(T, mode, projs, depth, tag=None):
    """evaluate the projections of a term with unit item coefficients.  Returns dict proj -> sympy series
    (FORM result times phase; NOT times T.coef), plus nin.  Cached on disk by content hash."""
    es = {}
    for pj in projs:
        e = term_expr(T, mode, pj)
        if e is None: return None
        es[pj] = e
    e0 = es[projs[0]]
    key = hashlib.sha1(repr(('v2', T.key(), mode, tuple(projs), depth) + (('xi1',) if XI1 else ())).encode()).hexdigest()[:16]
    cfn = os.path.join(CACHE, key + '.json')
    if os.path.exists(cfn):
        d = json.load(open(cfn))
        return {k: sp.sympify(v, locals=_LOC) for k, v in d['res'].items()}, d['nin']
    tag = tag or ('t' + key)
    prog = program([(pj, es[pj]) for pj in projs], mode, depth, tag, e0)
    fn = os.path.join(FW, tag + '.frm')
    open(fn, 'w').write(prog)
    t0 = time.time()
    r = subprocess.run([FORM, '-p', FORCER, '-q', '-t', FW, tag + '.frm'], cwd=FW, capture_output=True, text=True)
    res = {}
    for pj in projs:
        rf = os.path.join(FW, '%s_%s.res' % (tag, pj))
        if not os.path.exists(rf):
            raise RuntimeError('FORM failed for %s (%s): %s %s' % (tag, T, r.stdout[-3000:], r.stderr[-2000:]))
        res[pj] = sp.expand(parse_res(open(rf).read())*es[pj]['phase'])
        os.remove(rf)
    json.dump({'res': {k: str(v) for k, v in res.items()}, 'nin': e0['nin'], 'term': T.key(), 'mode': mode,
               'sec': time.time() - t0}, open(cfn, 'w'))
    os.remove(fn)
    return res, e0['nin']


# =================================================================== assembly
def ser(e, order, var=ep):
    """Laurent truncation at var^order of an expression rational in ep."""
    e = sp.sympify(e)
    if e == 0: return sp.Integer(0)
    e = sp.expand(e)
    if not e.has(var): return e
    # fast path: Laurent polynomial
    try:
        P = sp.Poly(sp.expand(e*var**12), var)
        out = 0
        for (k,), c in P.terms():
            if k - 12 <= order: out += c*var**(k - 12)
        return sp.expand(out)
    except sp.PolynomialError:
        pass
    s = sp.series(e, var, 0, order + 1).removeO()
    return sp.expand(s)


def norm_lemma(order=4):
    """e^{ep gE}/Gamma(1-ep) = exp(-sum_{k>=2} z_k ep^k / k)."""
    ex = -sum(Z[k]*ep**k/k for k in range(2, order + 1))
    return sp.expand(sp.series(sp.exp(ex), ep, 0, order + 1).removeO())


def rule_cj(R, nin, order=0):
    """R: Forcer result (times phase) as polynomial in rr; returns c_{nin} (series to ep^order)."""
    R = sp.expand(R)
    P = sp.Poly(R, rr) if R.has(rr) else None
    terms = P.terms() if P is not None else [((0,), R)]
    tot = 0
    for (a,), C in terms:
        f = sp.factorial(a + 1)
        for k in range(1, a + 3): f = f/(k + nin*ep)
        tot += C*f
    return ser(tot, order)


def lemma(cj, order=0, weights='rule'):
    N = norm_lemma(4)
    tot = 0
    for j, c in cj.items():
        w = sp.Rational(1, 1 + j) if weights == 'rule' else 1
        tot += -w*c
    return ser(sp.expand(N*tot), order)


def direct_xy(res, nall, order=0):
    """res: {'P1': v1, 'P2': v2} at Q_E^2 = 1 -> (x, y) with Lp restored."""
    f = sp.expand(sp.series(sp.exp(-nall*ep*Lp), ep, 0, 8).removeO())
    v1 = ser(sp.expand(res['P1']*f), order); v2 = ser(sp.expand(res['P2']*f), order)
    return sp.expand((4*v1 - v2)/3), sp.expand(4*(v2 - v1)/3)


def subs_xi(e):
    return sp.expand(sp.sympify(e).subs(gx, 1 - xi))


def nice(e, lo=-4, hi=0):
    e = sp.expand(e)
    parts = []
    for k in range(lo, hi + 1):
        c = sp.factor(e.coeff(ep, k))
        if c != 0: parts.append('(%s)*ep^%d' % (c, k))
    return ' + '.join(parts) if parts else '0'
