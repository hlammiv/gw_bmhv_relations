"""Referee J4f: FORM/Forcer pipeline for open-line Ward-violation terms, direct (d-dim, p != 0, up to three loops)
and rule mode (hard region p = 0, inner loops d-dim at d-dim q, outer 4D integral at fixed s, mode lemma).
Nothing is imported from calc/trackJ4f.  Conventions follow the earlier referee code calc/refJ4e/rpipe.py
(validated there against Paper II at two loops), re-validated here (val2.py).

Feynman rules (Minkowski): vertex i gbar^a ; fermion -i vbar-slash/D, D = -v^2 ; photon i gbar/D + i(1-xi) Kbar Kbar/D^2;
zero-momentum current site on line v: -i vhat^2 gbar^mu/(v^2)^2 = i gbar^mu (1/D + vbar^2/D^2);
i per loop; Minkowski bar dots -> minus Euclidean; D -> v_E^2; Forcer measure.
Chain: nodes left (outgoing end) to right (incoming end); props[i] sits between node i and node i+1.
 node types: ('V',pid) i gbar ; ('G',pid) gbar (contracted vertex subgraph, unit) ; ('SL',) vbar-slash (unit kinetic
 insertion, v = momentum of the adjacent props) ; ('MV',) gbar^mu (unit missing vertex) ; ('CV',) i gbar^mu (zero
 momentum photon of a vertex subgraph, the 'current' of that subgraph).
 prop types: 'P' ordinary, 'SITE' the current site.
"""
import os, sys, json, subprocess, hashlib, time, itertools
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import wmom3

FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
if os.environ.get('RJ_REMOTE'):
    FORM = 'form'; FORCER = os.environ['FORMPATH']
FW = os.path.join(HERE, 'fw'); os.makedirs(FW, exist_ok=True)
HDR = open(os.path.join(HERE, 'form_hdr.txt')).read()
ep, xi, L, r_ = sp.symbols('ep xi L r')
z2, z3, z4, z5 = sp.symbols('z2 z3 z4 z5')
I = sp.I
XI = os.environ.get('RJ_XI', 'xi')          # 'xi' symbolic or an integer string
LOOPV = ['k', 'l', 'm']


def say(*a): print(*a, flush=True)


class Chain:
    def __init__(self, nodes, props, coeff=1, proj='X'):
        assert len(props) == len(nodes) - 1
        self.nodes, self.props, self.coeff, self.proj = list(nodes), list(props), coeff, proj
        self.ph = {}
        for i, nd in enumerate(self.nodes):
            if nd[0] in ('V', 'G'):
                self.ph.setdefault(nd[1], []).append(i)
        for p, ends in self.ph.items():
            assert len(ends) == 2, (p, ends, nodes)

    def key(self):
        return json.dumps([self.nodes, self.props, self.proj])

    def nloops(self): return len(self.ph)


def route(ch):
    """photon momenta (loop labels) and prop momenta (dicts over k,l,m,p)"""
    pids = sorted(ch.ph)
    pm = {p: {LOOPV[i]: 1} for i, p in enumerate(pids)}
    v = {'p': 1}
    props = [None] * len(ch.props)
    for i in range(len(ch.nodes) - 1, -1, -1):
        nd = ch.nodes[i]
        if nd[0] in ('V', 'G'):
            K = pm[nd[1]]
            sgn = -1 if i == max(ch.ph[nd[1]]) else 1
            v = dict(v)
            for a, c in K.items(): v[a] = v.get(a, 0) + sgn*c
            v = {a: c for a, c in v.items() if c}
        if i >= 1: props[i - 1] = dict(v)
    assert v == {'p': 1}, v
    return pm, props


BV = {'k': 'kb', 'l': 'lb', 'm': 'mb', 'p': 'pb', 'q': 'qb'}


def bvec(m, ind=None):
    ts = [(v, c) for v, c in sorted(m.items()) if c]
    if ind is None:
        return '(' + '+'.join('(%d)*g_(1,%s)' % (c, BV[v]) for v, c in ts) + ')'
    return '(' + '+'.join('(%d)*%s(%s)' % (c, BV[v], ind) for v, c in ts) + ')'


def bdot(m1, m2):
    return '(' + '+'.join('(%d)*%s.%s' % (c1*c2, BV[a], BV[b]) for a, c1 in sorted(m1.items()) for b, c2 in sorted(m2.items()) if c1 and c2) + ')'


def runs(ch):
    """maximal runs of props separated by 2-valent nodes; returns run index per prop"""
    rid = []; cur = 0
    for i in range(len(ch.props)):
        if i > 0 and ch.nodes[i][0] in ('V', 'G'): cur += 1
        rid.append(cur)
    return rid


def expr(ch, cur, pmom, phm, den_prop, den_ph, outer=None, xival=XI):
    """FORM expression of the chain (with leading projector element added by caller).
    den_prop[i]: FORM name of denominator of prop i (None => outer, denominators dropped); den_ph[pid] likewise."""
    out = []
    for i, nd in enumerate(ch.nodes):
        t = nd[0]
        if t == 'V': out.append('i_*g_(1,ix%sn%d)' % (nd[1], i))
        elif t == 'G': out.append('g_(1,ix%sn%d)' % (nd[1], i))
        elif t == 'SL':
            v = pmom[i] if i < len(ch.props) else pmom[i - 1]
            out.append(bvec(v))
        elif t == 'MV': out.append('g_(1,%s)' % cur)
        elif t == 'CV': out.append('i_*g_(1,%s)' % cur)
        else: raise ValueError(nd)
        if i < len(ch.props):
            v = pmom[i]; d = den_prop[i]
            if ch.props[i] == 'P':
                out.append('(-i_)*%s' % bvec(v) + ('/%s.%s' % (d, d) if d else ''))
            else:
                if d:
                    out.append('i_*g_(1,%s)*(1/%s.%s + %s/%s.%s^2)' % (cur, d, d, bdot(v, v), d, d))
                else:   # outer site in rule mode: i gbar^mu s/(q^2)^2, s and (q^2)^-2 restored analytically
                    out.append('i_*g_(1,%s)' % cur)
    s = '*'.join(out)
    for pid, ends in ch.ph.items():
        a, b = ends
        x, y = 'ix%sn%d' % (pid, a), 'ix%sn%d' % (pid, b)
        K = phm[pid]; d = den_ph[pid]
        D = ('%s.%s' % (d, d)) if d else '1'
        if xival == '1':
            s += '*(i_*d_(%s,%s)/%s)' % (x, y, D)
        else:
            s += '*(i_*d_(%s,%s)/%s + i_*(1-xi)*%s*%s/%s^2)' % (x, y, D, bvec(K, x), bvec(K, y), D)
    return s


def indices(ch):
    out = ['mu']
    for pid, (a, b) in ch.ph.items():
        out += ['ix%sn%d' % (pid, a), 'ix%sn%d' % (pid, b)]
    return out


# ------------------------------------------------------------------ moment tables as FORM id statements
def momtable3(maxdeg):
    fn = os.path.join(FW, 'mom3_%d.h' % maxdeg)
    if os.path.exists(fn): return fn
    N = sp.Symbol('N')
    lines = []
    names = {(0, 0): 'Ukk', (1, 1): 'Ull', (2, 2): 'Umm', (0, 1): 'Ukl', (0, 2): 'Ukm', (1, 2): 'Ulm'}
    order = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    done = set()
    for d1 in range(maxdeg + 1):
        for d2 in range(maxdeg + 1 - d1):
            for d3 in range(maxdeg + 1 - d1 - d2):
                if (d1 + d2 + d3) % 2: continue
                T = wmom3.table3((d1, d2, d3), N)
                for tk, row in T.items():
                    td = dict(tk)
                    args = ','.join(str(td.get(o, 0)) for o in order)
                    if args in done: continue
                    done.add(args)
                    terms = []
                    for mk, C in row.items():
                        C = sp.factor(C.subs(N, 3 - 2*ep))
                        nu, de = sp.fraction(sp.together(C))
                        md = dict(mk)
                        mon = '*'.join('%s^%d' % (names[o], md[o]) for o in order if md.get(o, 0)) or '1'
                        terms.append('rat(%s,%s)*%s' % (sp.expand(nu), sp.expand(de), mon))
                    lines.append('id MOM(%s) = %s;' % (args, ' + '.join(terms) if terms else '0'))
    open(fn, 'w').write('\n'.join(lines).replace('**', '^') + '\n')
    return fn


def momtabler(maxdeg):
    """rule table: MOMR(ell,emm,elm,yl,ym) = E[Cll^ell Cmm^emm Clm^elm yl^yl ym^ym]"""
    fn = os.path.join(FW, 'momr_%d.h' % maxdeg)
    if os.path.exists(fn): return fn
    N = sp.Symbol('N')
    lines = []
    for dl in range(maxdeg + 1):
        for dm in range(maxdeg + 1 - dl):
            for ya in range(maxdeg + 1 - dl - dm):
                for yb in range(maxdeg + 1 - dl - dm - ya):
                    if (dl + dm) % 2: continue
                    if (ya + yb) % 2:
                        for es, mono in wmom3.gram_monos((dl, dm)):
                            lines.append('id MOMR(%d,%d,%d,%d,%d) = 0;' % (mono.get((0, 0), 0), mono.get((1, 1), 0), mono.get((0, 1), 0), ya, yb))
                        continue
                    T = wmom3.tabler((dl, dm), ya, yb, N)
                    for tk, row in T.items():
                        td = dict(tk)
                        terms = []
                        for mk, C in row.items():
                            C = sp.factor(C.subs(N, 3 - 2*ep))
                            nu, de = sp.fraction(sp.together(C))
                            md = dict(mk)
                            mon = '*'.join('%s^%d' % (nm, md[o]) for o, nm in (((0, 0), 'Ull'), ((1, 1), 'Umm'), ((0, 1), 'Ulm')) if md.get(o, 0)) or '1'
                            terms.append('rat(%s,%s)*%s' % (sp.expand(nu), sp.expand(de), mon))
                        lines.append('id MOMR(%d,%d,%d,%d,%d) = %s;' % (td.get((0, 0), 0), td.get((1, 1), 0), td.get((0, 1), 0), ya, yb, ' + '.join(terms) if terms else '0'))
    open(fn, 'w').write('\n'.join(lines).replace('**', '^') + '\n')
    return fn


# ------------------------------------------------------------------ direct mode
def direct_program(ch, depth, tag, maxdeg):
    pm, props = route(ch)
    pids = sorted(ch.ph)
    nph = len(pids)
    den_ph = {p: 'p%d' % (i + 1) for i, p in enumerate(pids)}
    rid = runs(ch)
    den_prop = ['p%d' % (nph + 1 + rid[i]) for i in range(len(ch.props))]
    # vertices
    vxs = []
    n = len(ch.nodes)
    for i, nd in enumerate(ch.nodes):
        if nd[0] not in ('V', 'G'): continue
        a = []
        a.append(den_prop[i] if i < n - 1 else 'Q')
        a.append('-' + den_prop[i - 1] if i > 0 else '-Q')
        a.append(('-' if i == max(ch.ph[nd[1]]) else '') + den_ph[nd[1]])
        vxs.append('vx(%s)' % ','.join(a))
    lv = [LOOPV[i] for i in range(nph)]
    FM = {LOOPV[i]: den_ph[p] for i, p in enumerate(pids)}
    projs = ('P1', 'P2') if ch.proj == 'X' else ('PS',)
    mt = momtable3(maxdeg)
    o = [HDR, '#include- forcer.h', 'V kb,lb,mb,pb;',
         'S xi,Xk,Xl,Xm,Tkk,Tll,Tmm,Tkl,Tkm,Tlm,Ukk,Ull,Umm,Ukl,Ukm,Ulm;', 'CF MOM;',
         'I ' + ','.join('%s=4' % x for x in indices(ch)) + ';', 'PolyRatFun rat;']
    for P in projs:
        cur = 'mu' if P == 'P1' else 'pb'
        lead = 'g_(1,mu)' if P == 'P1' else 'g_(1,pb)'
        o.append('L %s = %s*%s;' % (P, lead, expr(ch, cur, props, pm, den_prop, den_ph)))
    o += ['trace4,1;', 'contract;']
    if XI != 'xi': o.append('id xi = %s;' % XI)
    o.append('.sort')
    vs = lv
    for a in vs:
        for b in vs:
            if a <= b:
                o.append('id %sb.%sb = -(X%s*X%s+T%s%s);' % (a, b, a, b, a, b) if a != b else 'id %sb.%sb = -(X%s^2+T%s%s);' % (a, a, a, a, a))
        o.append('id %sb.pb = -X%s;' % (a, a))
    o.append('id pb.pb = -1;')
    o.append('.sort')
    o += ['multiply Tkk*Tll*Tmm*Tkl*Tkm*Tlm;',
          'id Tkk^n1?*Tll^n2?*Tmm^n3?*Tkl^n4?*Tkm^n5?*Tlm^n6? = MOM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);',
          '#include- %s' % mt, '.sort', 'if (count(MOM,1)) exit "moment table too small";']
    for i, a in enumerate(vs):
        for b in vs[i:]:
            if a == b: o.append('id U%s%s = %s.%s - X%s^2;' % (a, a, FM[a], FM[a], a))
            else: o.append('id U%s%s = %s.%s - X%s*X%s;' % (a, b, FM[a], FM[b], a, b))
    for a in vs: o.append('id X%s = %s.Q;' % (a, FM[a]))
    o += ['multiply %s;' % '*'.join(vxs), '.sort', 'PolyRatFun;',
          '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep;', '.sort']
    for P in projs: o.append('#write <%s_%s.res> "(%%E)", %s' % (tag, P, P))
    o.append('.end')
    return '\n'.join(o) + '\n', projs


def numdeg(ch):
    """max numerator degree in loop momenta (for the moment table)"""
    d = sum(1 for p in ch.props if p == 'P') + 2*sum(1 for p in ch.props if p == 'SITE') + sum(1 for nd in ch.nodes if nd[0] == 'SL')
    if XI != '1': d += 2*len(ch.ph)
    return d


def parse(txt):
    txt = txt.replace('\n', '').replace(' ', '').replace('^', '**').replace('i_', 'I')
    return sp.sympify(txt, locals={'ep': ep, 'xi': xi, 'I': sp.I, 'r': r_, 'z2': z2, 'z3': z3, 'z4': z4, 'z5': z5,
                                   'rat': lambda a, b: a/b})


def formrun(prog, tag, projs, name):
    cache = os.path.join(FW, tag + '.json')
    if os.path.exists(cache):
        return {k: parse(v) for k, v in json.load(open(cache)).items()}
    t0 = time.time()
    open(os.path.join(FW, tag + '.frm'), 'w').write(prog)
    r = subprocess.run([FORM, '-p', FORCER, '-q', tag + '.frm'], cwd=FW, capture_output=True, text=True)
    raw = {}
    for P in projs:
        fn = os.path.join(FW, '%s_%s.res' % (tag, P))
        if r.returncode != 0 or not os.path.exists(fn):
            raise RuntimeError('FORM failed %s %s\n%s\n%s' % (name, tag, r.stdout[-3000:], r.stderr[-1000:]))
        raw[P] = open(fn).read()
        os.remove(fn)
    json.dump(raw, open(cache, 'w'))
    try: os.remove(os.path.join(FW, tag + '.frm'))
    except OSError: pass
    say('    [%s %s %.1fs]' % (name, tag, time.time() - t0))
    return {k: parse(v) for k, v in raw.items()}


def edeg(t):
    for f in sp.Mul.make_args(t):
        if f == ep: return 1
        if f.is_Pow and f.base == ep: return int(f.exp)
    return 0


def trunc(e, order):
    e = sp.expand(e)
    return sp.Add(*[t for t in sp.Add.make_args(e) if edeg(t) <= order])


def pole(e):
    e = sp.expand(e)
    return sp.Add(*[t for t in sp.Add.make_args(e) if edeg(t) < 0])


def direct(ch, acc, name='', extra=1):
    """returns dict: for proj 'X': {'x','y'} ; for 'S': {'a'} ; exact through ep^acc, with L; includes ch.coeff
    (the caller passes acc large enough for the coefficient's poles)."""
    nL = ch.nloops()
    depth = nL + acc + extra
    maxdeg = numdeg(ch)
    maxdeg += maxdeg % 2
    prog, projs = direct_program(ch, depth, 'TAG', maxdeg)
    tag = 'd%s_' % XI + hashlib.sha1(prog.encode()).hexdigest()[:14]
    prog = prog.replace('TAG', tag)
    raw = formrun(prog, tag, projs, name)
    pre = I**nL
    lg = sp.series(sp.exp(-nL*ep*L), ep, 0, acc + 7).removeO()
    if ch.proj == 'X':
        P1 = sp.expand(raw['P1']*pre/(16*I)*lg)
        P2 = sp.expand(raw['P2']*pre/(4*I*(-1))*lg)
        x = (4*P1 - P2)/3; y = 4*(P2 - P1)/3
        return {'x': trunc(sp.expand(ch.coeff*x), acc), 'y': trunc(sp.expand(ch.coeff*y), acc)}
    PS = sp.expand(raw['PS']*pre/(4*I*(-1))*lg)
    return {'a': trunc(sp.expand(ch.coeff*I*PS), acc)}


# ------------------------------------------------------------------ rule mode
def rule_piece(ch, acc, name='', extra=1):
    """hard region of one group term (site prop = outer momentum q).  Returns (Lin, c) with c the coefficient of
    s^{-Lin ep} in G(s) (x-projection, i.e. tr[gbar_mu G^mu]/(16 i)), exact through ep^acc."""
    pm, props = route(ch)
    js = ch.props.index('SITE')
    # p = 0
    pm0 = {p: {a: c for a, c in v.items() if a != 'p'} for p, v in pm.items()}
    pr0 = [{a: c for a, c in v.items() if a != 'p'} for v in props]
    vs = pr0[js]
    # eliminate one loop momentum with coefficient +-1 in vs: vs = c*e + rest -> e = c*(q - rest)
    e = next(a for a in LOOPV if abs(vs.get(a, 0)) == 1)
    c = vs[e]
    def sub(v):
        v = dict(v); ce = v.pop(e, 0)
        if ce:
            v['q'] = v.get('q', 0) + ce*c
            for a, cc in vs.items():
                if a != e: v[a] = v.get(a, 0) - ce*c*cc
        return {a: cc for a, cc in v.items() if cc}
    pmq = {p: sub(v) for p, v in pm0.items()}
    prq = [sub(v) for v in pr0]
    assert prq[js] == {'q': 1}
    inner_v = [a for a in LOOPV if a != e and any(a in v for v in prq + list(pmq.values()))]
    Lin = len(inner_v)
    isout = lambda v: set(v) <= {'q'}
    # Forcer names: inner photons first (their momenta are the inner basis), then other inner lines
    pids = sorted(ch.ph)
    den_ph = {}; names = []
    lab = {LOOPV[i]: p for i, p in enumerate(pids)}
    FM = {}
    cnt = 0
    for a in inner_v:
        p = lab[a]
        assert pmq[p] == {a: 1}
        cnt += 1; den_ph[p] = 'p%d' % cnt; FM[a] = den_ph[p]
    for p in pids:
        if p not in den_ph:
            if isout(pmq[p]): den_ph[p] = None
            else: cnt += 1; den_ph[p] = 'p%d' % cnt
    rid = runs(ch)
    runname = {}
    den_prop = []
    for i in range(len(ch.props)):
        if isout(prq[i]): den_prop.append(None); continue
        if rid[i] not in runname:
            cnt += 1; runname[rid[i]] = 'p%d' % cnt
        den_prop.append(runname[rid[i]])
    # union-find over nodes (3-valent ones) contracting outer lines
    n = len(ch.nodes)
    par = list(range(n))
    def find(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    def union(a, b): par[find(a)] = find(b)
    # 2-valent nodes join their two props: treat by uniting the node with neighbours along a run
    for i, nd in enumerate(ch.nodes):
        if nd[0] not in ('V', 'G') and 0 < i < n - 1:
            pass
    # run endpoints: for each run, left 3-valent node and right 3-valent node
    run_ends = {}
    for i in range(len(ch.props)):
        R = rid[i]
        lo, hi = run_ends.get(R, (i, i + 1))
        run_ends[R] = (min(lo, i), max(hi, i + 1))
    site_run = rid[js]
    for R, (lo, hi) in run_ends.items():
        if R == site_run: continue
        i0 = [i for i in range(len(ch.props)) if rid[i] == R][0]
        if den_prop[i0] is None: union(lo, hi)
    for p, (a, b) in ch.ph.items():
        if den_ph[p] is None: union(a, b)
    inc = {}
    def addin(node, s): inc.setdefault(find(node), []).append(s)
    for R, (lo, hi) in run_ends.items():
        i0 = [i for i in range(len(ch.props)) if rid[i] == R][0]
        if R == site_run:
            addin(lo, 'Q'); addin(hi, '-Q')
            continue
        if den_prop[i0] is None: continue
        addin(lo, den_prop[i0]); addin(hi, '-' + den_prop[i0])
    for p, (a, b) in ch.ph.items():
        if den_ph[p] is None: continue
        addin(a, den_ph[p]); addin(b, '-' + den_ph[p])
    # 2-valent inner vertices (e.g. an end node whose external leg carries p = 0): merge the two lines
    def sg(e): return (-1, e[1:]) if e.startswith('-') else (1, e)
    merges = []
    while True:
        two = [v for v, es in inc.items() if len(es) == 2 and all(sg(e)[1] != 'Q' for e in es)]
        if not two: break
        v = two[0]
        (s1, A), (s2, B) = sg(inc[v][0]), sg(inc[v][1])
        if A == B: raise RuntimeError('tadpole-like 2-valent vertex')
        fac = -s1*s2                     # B = fac * A
        merges.append((B, A))
        den_prop = [A if d == B else d for d in den_prop]
        den_ph = {p: (A if d == B else d) for p, d in den_ph.items()}
        del inc[v]
        for w, es in inc.items():
            new = []
            for e in es:
                t, nm = sg(e)
                if nm == B:
                    t2 = t*fac
                    new.append(('-' if t2 < 0 else '') + A)
                else: new.append(e)
            inc[w] = new
        FM = {a: (('-' if fac < 0 else '') + A if nm == B else nm) for a, nm in FM.items()}
    vxs = ['vx(%s)' % ','.join(v) for v in inc.values() if v]
    FMg = {a: sg(nm) for a, nm in FM.items()}
    def fdot(a, b):
        sa, na = FMg[a]; sb, nb = FMg[b]
        return '%s%s.%s' % ('-' if sa*sb < 0 else '+', na, nb)
    def fq(a):
        sa, na = FMg[a]
        return '%s%s.Q' % ('-' if sa < 0 else '+', na)
    # FORM
    mt = momtabler(numdeg_rule(ch))
    o = [HDR, '#include- forcer.h', 'V kb,lb,mb,qb;',
         'S xi,r,sr,Xl,Xm,Cll,Cmm,Clm,yl,ym,Ull,Umm,Ulm;', 'CF MOMR;',
         'I ' + ','.join('%s=4' % x for x in indices(ch)) + ';', 'PolyRatFun rat;']
    o.append('L P1 = g_(1,mu)*%s;' % expr(ch, 'mu', prq, pmq, den_prop, den_ph))
    o += ['trace4,1;', 'contract;']
    if XI != 'xi': o.append('id xi = %s;' % XI)
    o.append('.sort')
    # inner vectors relabelled to l, m
    ren = {a: ['l', 'm'][i] for i, a in enumerate(inner_v)}
    o.append('id qb.qb = -r;')
    for a in inner_v:
        A = ren[a]
        o.append('id %sb.qb = -(r*X%s + sr*y%s);' % (a, A, A))
    for i, a in enumerate(inner_v):
        for b in inner_v[i:]:
            A, B = ren[a], ren[b]
            if a == b:
                o.append('id %sb.%sb = -(r*X%s^2 + 2*sr*X%s*y%s + C%s%s + (1-r)*y%s^2);' % (a, a, A, A, A, A, A, A))
            else:
                o.append('id %sb.%sb = -(r*X%s*X%s + sr*(X%s*y%s+X%s*y%s) + C%s%s + (1-r)*y%s*y%s);' % (a, b, A, B, A, B, B, A, A, B, A, B))
    o += ['.sort', 'multiply Cll*Cmm*Clm*yl*ym;',
          'id Cll^n1?*Cmm^n2?*Clm^n3?*yl^n4?*ym^n5? = MOMR(n1-1,n2-1,n3-1,n4-1,n5-1);',
          '#include- %s' % mt, '.sort', 'if (count(MOMR,1)) exit "rule table too small";',
          'repeat id sr^2 = r - r^2;', '.sort', 'if (count(sr,1)) exit "odd sr left";']
    for i, a in enumerate(inner_v):
        for b in inner_v[i:]:
            A, B = ren[a], ren[b]
            if a == b: o.append('id U%s%s = %s - X%s^2;' % (A, A, fdot(a, a), A))
            else: o.append('id U%s%s = %s - X%s*X%s;' % (A, B, fdot(a, b), A, B))
    for a in inner_v: o.append('id X%s = %s;' % (ren[a], fq(a)))
    depth = Lin + acc + extra
    if Lin:
        o += ['multiply %s;' % '*'.join(vxs), '.sort', 'PolyRatFun;',
              '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep,r;', '.sort']
    else:
        o += ['B ep,r;', '.sort']
    o += ['#write <TAG_P1.res> "(%E)", P1', '.end']
    prog = '\n'.join(o) + '\n'
    tag = 'r%s_' % XI + hashlib.sha1(prog.encode()).hexdigest()[:14]
    prog = prog.replace('TAG', tag)
    raw = formrun(prog, tag, ('P1',), name)['P1']
    # outer integral: integrand s (q_E^2)^{-3 - Lin ep} sum_a C_a r^a ;  int d^4qbar_E/pi^2 -> sum C_a (a+1)!/prod_{k=1}^{a+2}(k+Lin ep)
    raw = sp.expand(raw)
    poly = sp.Poly(raw, r_)
    tot = 0
    for (a,), Ca in poly.terms():
        fac = sp.factorial(a + 1)
        for kk in range(1, a + 3): fac = fac/(kk + Lin*ep)
        tot += Ca*fac
    cval = sp.expand(tot*I**(1 + Lin)/(16*I)*ch.coeff)
    cval = sp.series(cval, ep, 0, acc + 1).removeO()
    return Lin, trunc(sp.expand(cval), acc)


def numdeg_rule(ch):
    d = sum(1 for p in ch.props if p == 'P') + sum(1 for nd in ch.nodes if nd[0] == 'SL')
    if XI != '1': d += 2*len(ch.ph)
    return d + d % 2


def lemma(cs, acc=0):
    """cs: dict j -> c_j ; returns e^{ep gE}/Gamma(1-ep) * sum_j (-c_j/(1+j)) through ep^acc"""
    norm = sp.exp(-sum(sp.Symbol('z%d' % k)*ep**k/k for k in range(2, 6)))
    norm = sp.series(norm, ep, 0, 6).removeO()
    tot = sp.expand(sum(-c/(1 + j) for j, c in cs.items()))
    return trunc(sp.expand(tot*norm), acc)


def h2_check(cs):
    """sum_j c_j s^{-j ep} pole-free for all ln s ?"""
    ls = sp.Symbol('ls')
    tot = 0
    for j, c in cs.items():
        tot += c*sp.series(sp.exp(-j*ep*ls), ep, 0, 6).removeO()
    return sp.simplify(pole(sp.expand(tot))) == 0
