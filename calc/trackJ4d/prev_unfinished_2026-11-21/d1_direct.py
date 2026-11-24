#!/usr/bin/env python3
"""Track J4d, d1: DIRECT massless evaluation (FORM + Forcer) of the same three-loop Ward-violation groups, at
p != 0, all loops in d dimensions, no mode expansion.

Integrands: gr_lib.build (shared with the rule, as in calc/trackJ4c/g4); the dressed photon uses the closed form
of calc/trackM3 (exact in eps; checked against the rule's own bubble in dress.py), with
I0 = G(1,1) (-k^2)^{-eps} -> Forcer's ex(k)/ep.  Forest counterterms are inserted as Lagrangian counterterm
vertices with the values of Papers I/II as recomputed in calc/trackM3/fermion2.out (one loop -xi/eps;
two loops c_kin^sing, c_vert^sing of Y^2 TrY^2), NOT the rule's -K.
Hat moments: isotropic pairing table (algorithm of calc/refJ4c/r0_hattable.py, re-implemented here).
Minkowski -> Euclidean: every dot product a.b -> -(a.b)_E, every 1/v^2 -> -1/v_E^2, measure unchanged.
The log is restored from the homogeneity (-p^2)^{-n eps} of each piece (n = loops incl. the ex insertions).
Usage: python3 -I d1_direct.py <part> [depth]   part in {cal, Y4T2, Y2T22}; writes fw/d1_<part>.json and prints.
"""
import os, sys, json, time, subprocess, itertools
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from tl_lib import *
from tl_lib import _sym
import dress

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read().strip()
if os.environ.get('J4D_WS'):           # larger WorkSpace (the doubled ex insertion needs it), still far below 2 GB
    HDR = HDR.replace('#: WorkSpace 10M', '#: WorkSpace %s' % os.environ['J4D_WS'])
T0 = time.time()
def say(*a): print(*a, flush=True)

K_, L_ = (1, 0, 0), (0, 1, 0)
PK, PKL, PL = (1, 0, 1), (1, 1, 1), (0, 1, 1)
I0X = sp.Symbol('I0X')
ep = sp.Symbol('ep')

# ------------------------------------------------------------------ exact dressing (calc/trackM3 closed form)
iep, iD1 = sp.symbols('iep iD1')     # 1/ep and 1/(d-1) as symbols: all python coefficients stay polynomial
WSYM = {}                             # hat-moment weights (rational in ep) -> symbols W<n>

def exact_pi():
    dd = 4 - 2*eps
    rb, rh = qq, Hqq
    P1 = -I0X*(2 - dd)*iD1 - sp.Rational(2, 3)*iep
    P2 = -I0X*iD1*(dd/2*rb + rh) + (2*rb + rh)/3*iep + rb/3
    return sp.expand(P1), sp.expand(P2)

def wsym(w):
    w = sp.factor(w)
    if w not in WSYM:
        WSYM[w] = sp.Symbol('W%d' % (len(WSYM) + 1))
    return WSYM[w]

def dopts(m, n=1):
    P1, P2 = exact_pi()
    return dress.dressed_options(m, P1, P2, n)

# ------------------------------------------------------------------ hat moments (isotropic pairings)
def _matchings(slots):
    if not slots:
        yield []; return
    a = slots[0]
    for i in range(1, len(slots)):
        rest = slots[1:i] + slots[i + 1:]
        for m in _matchings(rest):
            yield [(a, slots[i])] + m

def _cycles(m1, m2, nslot):
    adj1 = {}; adj2 = {}
    for a, b in m1: adj1[a] = b; adj1[b] = a
    for a, b in m2: adj2[a] = b; adj2[b] = a
    seen = set(); cyc = 0
    for s in range(nslot):
        if s in seen: continue
        cyc += 1; x = s; use1 = True
        while True:
            seen.add(x); y = adj1[x] if use1 else adj2[x]; seen.add(y); use1 = not use1; x = y
            if x == s and use1: break
    return cyc

def _pattern(Ks, Ls, c):
    ks = list(range(Ks)); ls = list(range(Ks, Ks + Ls))
    m = [(ks[i], ls[i]) for i in range(c)]
    rk = ks[c:]; rl = ls[c:]
    m += [(rk[2*i], rk[2*i + 1]) for i in range(len(rk)//2)]
    m += [(rl[2*i], rl[2*i + 1]) for i in range(len(rl)//2)]
    return m

@functools.lru_cache(maxsize=None)
def hat_class(Ks, Ls):
    """{(a,b,c): [(coef, a2, b2, c2)]}: E[(kh^2)^a (lh^2)^b (kh.lh)^c] = sum coef Kp^a2 Lp^b2 Xp^c2 (Euclidean,
    hat = n-dim subspace of the (d-1)-dim space perpendicular to p), 2a+c = Ks, 2b+c = Ls."""
    cs = [c for c in range(min(Ks, Ls) + 1) if (Ks - c) % 2 == 0]
    nslot = Ks + Ls
    cnt = {c: defaultdict(lambda: defaultdict(int)) for c in cs}
    pats = {c: _pattern(Ks, Ls, c) for c in cs}
    for m in _matchings(list(range(nslot))):
        t = sum(1 for (x, y) in m if (x < Ks) != (y < Ks))
        for c in cs:
            cnt[c][t][_cycles(m, pats[c], nslot)] += 1
    def C(dim):
        return sp.Matrix([[sum(v*dim**k for k, v in cnt[c][t].items()) for t in cs] for c in cs])
    D = 3 - 2*eps; n = -2*eps
    Rm = sp.simplify(C(n)*C(D).inv())
    out = {}
    for i, c in enumerate(cs):
        out[((Ks - c)//2, (Ls - c)//2, c)] = [(sp.factor(sp.cancel(Rm[i, j])), (Ks - c2)//2, (Ls - c2)//2, c2)
                                            for j, c2 in enumerate(cs) if sp.cancel(Rm[i, j]) != 0]
    return out

def hat_moment(a, b, c):
    return hat_class(2*a + c, 2*b + c)[(a, b, c)]

# ------------------------------------------------------------------ Euclidean conversion
KK, KL, LL, KQ, LQ, Kp, Lp_, Xp = sp.symbols('KK KL LL KQ LQ Kp Lpp Xp')
hk, hl, hkl = sp.symbols('hk hl hkl')

def to_euclid(terms, exm):
    """terms (graph basis) -> dict {(dens tuple, expower): polynomial in KK,KL,LL,KQ,LQ (Euclidean, Q.Q = 1)}."""
    out = defaultdict(lambda: 0)
    S = {_sym('kk'): -(KK - hk), _sym('kl'): -(KL - hkl), _sym('ll'): -(LL - hl), _sym('kp'): -KQ,
         _sym('lp'): -LQ, _sym('pp'): -1, _sym('Hkk'): -hk, _sym('Hkl'): -hkl, _sym('Hll'): -hl}
    for T in terms:
        num = sp.expand(T.c*T.num)
        P = sp.Poly(num, I0X)
        for (e,), c in P.terms():
            c = sp.expand(c.xreplace(S))
            sg = 1
            for m, pw in T.dens.items(): sg *= (-1)**pw
            # hat moments
            Ph = sp.Poly(c, hk, hl, hkl)
            res = 0
            for (a, b, cc), co in Ph.terms():
                if a == b == cc == 0:
                    res += co; continue
                for (w, a2, b2, c2) in hat_moment(a, b, cc):
                    res += co*wsym(w)*Kp**a2*Lp_**b2*Xp**c2
            res = sp.expand(res.xreplace({Kp: KK - KQ**2, Lp_: LL - LQ**2, Xp: KL - KQ*LQ}))
            key = (tuple(sorted(T.dens.items())), e)
            out[key] += sg*res
    return out

# ------------------------------------------------------------------ Forcer topologies
# graph momenta k, l (basis (k,l,p)); Forcer: K = -p_k, L = -p_l, Q = p.
TOPO = {
 'one': dict(vx='vx(Q,-p1,-p2)*vx(p1,p2,-Q)', K='p1', L=None, lines={K_: ['p1'], PK: ['p2']}),
 'R': dict(vx='vx(Q,-p1,-p2)*vx(p1,-p3,-p4)*vx(p3,p4,-p5)*vx(p5,p2,-Q)', K='p2', L='p4',
           lines={K_: ['p2'], PKL: ['p3'], L_: ['p4'], PK: ['p1', 'p5']}),
 'X': dict(vx='vx(Q,-p1,-p2)*vx(p1,-p3,-p4)*vx(p3,p2,-p5)*vx(p5,p4,-Q)', K='p2', L='p4',
           lines={PK: ['p1'], K_: ['p2'], PKL: ['p3'], L_: ['p4'], PL: ['p5']}),
}

def frm_coef(c):
    c = sp.expand(c).subs(eps, ep)
    assert not c.has(I), c
    return '(%s)' % str(c).replace('**', '^')

def job_form(name, topo, euc, exm):
    """one FORM expression for a job."""
    t = TOPO[topo]
    parts = []
    for (dens, e), poly in euc.items():
        poly = sp.expand(poly)
        if poly == 0: continue
        dstr = []
        for m, pw in dens:
            ls = t['lines'][normsign(m)]
            if len(ls) == 1:
                dstr.append('%s.%s^%d' % (ls[0], ls[0], -pw))
            else:     # split a doubled line onto its two Forcer momenta
                dstr.append('%s.%s^-1*%s.%s^%d' % (ls[0], ls[0], ls[1], ls[1], 1 - pw))
        exs = ''
        if e:
            exl = t['K'] if normsign(exm) == K_ else t['L']
            exs = '*ex(%s)*iep^%d' % (','.join([exl]*e), e)
        P = sp.Poly(poly, KK, KL, LL, KQ, LQ)
        for mon, co in P.terms():
            if co == 0: continue
            a, b, c, d_, f = mon
            dots = []
            KF, LF = t['K'], t['L']
            if a: dots.append('%s.%s^%d' % (KF, KF, a))
            if b: dots.append('(%s.%s)^%d' % (KF, LF, b))      # K.L = (-p_k).(-p_l)
            if c: dots.append('%s.%s^%d' % (LF, LF, c))
            if d_: dots.append('(-%s.Q)^%d' % (KF, d_))
            if f: dots.append('(-%s.Q)^%d' % (LF, f))
            parts.append('%s*%s%s' % (frm_coef(co), '*'.join(dots + dstr) or '1', exs))
    if not parts:
        return None
    return 'L E%s = (%s)*VXD;' % (name.replace('_', ''), '+\n  '.join(parts))

def run_jobs(setname, jobs, depth):
    """jobs: list of (name, topo, euc, exm).  Returns {name: sympy value (Q.Q = 1)}."""
    cache = os.path.join(FW, 'd1_%s_d%d.json' % (setname, depth))
    if os.path.exists(cache):
        return {k: sp.sympify(v) for k, v in json.load(open(cache)).items()}
    res = {}
    bytopo = defaultdict(list)
    for j in jobs: bytopo[j[1]].append(j)
    for topo, js in bytopo.items():
        L = ['#-', HDR, '#include- forcer.h', 'S VXD,xi,iep,iD1%s;' % ''.join(',' + str(v) for v in WSYM.values())]
        names = []
        for name, _, euc, exm in js:
            s = job_form(name, topo, euc, exm)
            if s is None:
                res[name] = sp.Integer(0); continue
            L.append(s); names.append(name)
        if not names: continue
        L += ['.sort', 'id VXD = %s;' % TOPO[topo]['vx'], 'id Q.Q = 1;', '.sort', 'PolyRatFun rat;',
              'id ep^n1? = rat(ep^n1,1);', 'id iep^n1? = rat(1,ep^n1);', 'id iD1^n1? = rat(1,(3-2*ep)^n1);']
        for w, ws in WSYM.items():
            nn, dn = sp.fraction(sp.together(w.subs(eps, ep)))
            L.append('id %s = rat(%s,%s);' % (ws, str(sp.expand(nn)).replace('**', '^'), str(sp.expand(dn)).replace('**', '^')))
        L += ['.sort',
              'PolyRatFun;', '.sort', '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep;', '.sort',
              'Format nospaces;', 'Format 255;']
        for nm in names:
            L.append('#write <%s_%s.res> "(%%E)", E%s' % (setname, nm, nm.replace('_', '')))
        L.append('.end')
        fn = os.path.join(FW, 'd1_%s_%s.frm' % (setname, topo))
        open(fn, 'w').write('\n'.join(L) + '\n')
        p = subprocess.run([FORM, '-p', FORCER, '-q', os.path.basename(fn)], cwd=FW, capture_output=True, text=True)
        for nm in names:
            rf = os.path.join(FW, '%s_%s.res' % (setname, nm))
            if not os.path.exists(rf):
                print(p.stdout[-4000:], p.stderr[-2000:]); raise SystemExit('FORM failed ' + setname + ' ' + topo)
            txt = open(rf).read().replace('\n', '').replace(' ', '').replace('^', '**')
            res[nm] = sp.sympify(txt, locals={'ep': ep, 'z2': z2, 'z3': z3, 'z4': z4, 'z5': z5})
            os.remove(rf)
        say('   FORM %s/%s done (%d jobs, %.0fs)' % (setname, topo, len(names), time.time() - T0))
    json.dump({k: str(v) for k, v in res.items()}, open(cache, 'w'))
    return res

# ------------------------------------------------------------------ jobs
def insertions(items):
    out = []
    for i, it in enumerate(items):
        if it[0] == 'S':
            out.append((it[1], items[:i] + [('I', it[1])] + items[i + 1:]))
    return out

def mkjob(name, topo, chains, glines, coef, exm, nloops):
    """returns list of jobs (P1 and P2) with the loop-homogeneity bookkeeping."""
    T = build(chains, glines, {}, coef, ['P1', 'P2'])
    out = []
    for pj, fac in (('P1', 1/(16*I)), ('P2', 1/(4*I*(-1)))):     # P2: 1/pbar^2 with pp (Minkowski) = -1
        terms = [Term(t.c*fac, t.num, t.dens) for t in T[pj]]
        euc = to_euclid(terms, exm)
        # split by ex power: loops = nloops + e
        bye = defaultdict(dict)
        for (dens, e), v in euc.items():
            bye[e][(dens, e)] = v
        for e, sub in bye.items():
            out.append(('%s_%s_e%d' % (name, pj, e), topo, sub, exm, nloops + e))
    return out

one = [('V', 'a1'), ('S', PK), ('V', 'a2')]
graphs = {
 'R': [('V', 'a1'), ('S', PK), ('V', 'a3'), ('S', PKL), ('V', 'a4'), ('S', PK), ('V', 'a2')],
 'X': [('V', 'a1'), ('S', PK), ('V', 'a3'), ('S', PKL), ('V', 'a2'), ('S', PL), ('V', 'a4')],
}
cf1 = (5 + xi)/6
d1s = -xi*iep                                             # one-loop delta_2 = delta_1 (Paper I)
ckin2 = -(93*xi**2 - 16*xi - 157)/720*iep                 # two-loop Y^2 TrY^2 singular (calc/trackM3/fermion2.out)
cvert2 = -(24*xi**2 - 3*xi - 1)/180*iep
cfin2 = (471*xi**2 - 92*xi + 1221)/43200
x2tot = (153 + 4*xi + 3*xi**2)/720*iep + cfin2            # own violation of the two-loop counterterms

def groups_Y4T2():
    """{group label: list of jobs}; labels as in w2_rule.py."""
    G_ = {}
    gl_tree = gauge(K_)
    for gname, items in graphs.items():
        for dname, dm in (('k', K_), ('l', L_)):
            gk = dopts(K_) if dname == 'k' else gauge(K_)
            gl_ = dopts(L_) if dname == 'l' else gauge(L_)
            gl = [(('f', 'a1'), ('f', 'a2'), gk), (('f', 'a3'), ('f', 'a4'), gl_)]
            for si, (m, ch) in enumerate(insertions(items)):
                lab = '%s_%s_s%d' % (gname, dname, si + 1)
                jobs = mkjob(lab + 'g', gname, [(1, ch, False)], gl, I**2, dm, 2)
                # forest counterterm graphs (Lagrangian counterterms)
                glD = [(('f', 'a1'), ('f', 'a2'), dopts(K_))]
                glT = [(('f', 'a1'), ('f', 'a2'), gauge(K_))]
                def kin(c, glx, side, ex_, nl):
                    ch2 = [('V', 'a1'), ('S', PK), ('K', PK, c), ('S', PK), ('V', 'a2')]
                    pos = 1 if side == 'L' else 3
                    ch2 = ch2[:pos] + [('I', PK)] + ch2[pos + 1:]
                    return mkjob(lab + 'f', 'one', [(1, ch2, False)], glx, I, ex_, nl)
                def vert(c, glx, ex_, nl):
                    return mkjob(lab + 'f', 'one', [(1, [('V', 'a1'), ('I', PK), ('V', 'a2')], False)], glx, I*c, ex_, nl)
                if gname == 'R' and dname == 'k' and si in (0, 2):
                    jobs += kin(d1s, glD, 'L' if si == 0 else 'R', K_, 1)
                if gname == 'R' and dname == 'l' and si in (0, 2):
                    jobs += kin(ckin2, glT, 'L' if si == 0 else 'R', None, 1)
                if gname == 'X' and ((dname == 'k' and si == 0) or (dname == 'l' and si == 2)):
                    jobs += vert(d1s, glD, K_, 1)
                if gname == 'X' and ((dname == 'k' and si == 2) or (dname == 'l' and si == 0)):
                    jobs += vert(cvert2, glT, None, 1)
                G_[lab] = jobs
    glD = [(('f', 'a1'), ('f', 'a2'), dopts(K_))]
    glT = [(('f', 'a1'), ('f', 'a2'), gauge(K_))]
    for c, nm, glx, ex_ in ((cf1, 'O1f', glD, K_), (cfin2, 'O2f', glT, None)):
        fct = [('V', 'a1'), ('S', PK), ('K', PK, c), ('S', PK), ('V', 'a2')]
        for pos in (1, 3):
            ch2 = fct[:pos] + [('I', PK)] + fct[pos + 1:]
            G_['%s_s%d' % (nm, pos)] = mkjob('%s_s%d' % (nm, pos), 'one', [(1, ch2, False)], glx, I, ex_, 1)
    G_['T1'] = mkjob('T1', 'one', [(1, [('V', 'a1'), ('S', PK), ('M', cf1), ('S', PK), ('V', 'a2')], False)], glD, I, K_, 1)
    G_['T2'] = mkjob('T2', 'one', [(1, [('V', 'a1'), ('S', PK), ('M', x2tot), ('S', PK), ('V', 'a2')], False)], glT, I, None, 1)
    return G_

def groups_cal():
    G_ = {}
    glT = [(('f', 'a1'), ('f', 'a2'), gauge(K_))]
    glD = [(('f', 'a1'), ('f', 'a2'), dopts(K_))]
    G_['one'] = mkjob('one', 'one', [(1, insertions(one)[0][1], False)], glT, I, None, 1)
    G_['Y2T2'] = mkjob('Y2T2', 'one', [(1, insertions(one)[0][1], False)], glD, I, K_, 1)
    gl = [(('f', 'a1'), ('f', 'a2'), gauge(K_)), (('f', 'a3'), ('f', 'a4'), gauge(L_))]
    for gname, items in graphs.items():
        for si, (m, ch) in enumerate(insertions(items)):
            lab = 'Y4_%s_s%d' % (gname, si + 1)
            G_[lab] = mkjob(lab, gname, [(1, ch, False)], gl, I**2, None, 2)
    # Y^4 counterterm graphs: delta_2 + c_f kinetic (sites, F_mis), delta_1 vertices
    fct = [('V', 'a1'), ('S', PK), ('K', PK, d1s + cf1), ('S', PK), ('V', 'a2')]
    for pos in (1, 3):
        ch2 = fct[:pos] + [('I', PK)] + fct[pos + 1:]
        G_['Y4_kin_s%d' % pos] = mkjob('Y4_kin_s%d' % pos, 'one', [(1, ch2, False)], glT, I, None, 1)
    G_['Y4_mis'] = mkjob('Y4_mis', 'one', [(1, [('V', 'a1'), ('S', PK), ('M', cf1), ('S', PK), ('V', 'a2')], False)], glT, I, None, 1)
    G_['Y4_vert'] = mkjob('Y4_vert', 'one', [(1, insertions(one)[0][1], False)], glT, I*2*d1s, None, 1)
    return G_

def groups_Y2T22():
    glDD = [(('f', 'a1'), ('f', 'a2'), dopts(K_, 2))]
    return {'Y2T22': mkjob('Y2T22', 'one', [(1, insertions(one)[0][1], False)], glDD, I, K_, 1)}

def evaluate(setname, G_, depth):
    jobs = [j for js in G_.values() for j in js]
    vals = run_jobs(setname, [(j[0], j[1], j[2], j[3]) for j in jobs], depth)
    out = {}
    for lab, js in G_.items():
        P = {'P1': 0, 'P2': 0}
        for (name, topo, euc, exm, nl) in js:
            v = sp.expand(vals[name].subs(ep, eps))
            pj = 'P1' if '_P1_' in name else 'P2'
            P[pj] += with_L(v, nl)
        x = sp.expand((4*P['P1'] - P['P2'])/3); y = sp.expand(4*(P['P2'] - P['P1'])/3)
        out[lab] = (fin(x), fin(y))
    return out

if __name__ == '__main__':
    part = sys.argv[1]
    depth = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    G_ = {'cal': groups_cal, 'Y4T2': groups_Y4T2, 'Y2T22': groups_Y2T22}[part]()
    say('[%s] %d groups, %d jobs built (%.0fs)' % (part, len(G_), sum(len(v) for v in G_.values()), time.time() - T0))
    out = evaluate(part, G_, depth)
    tot = [0, 0]
    for lab, (x, y) in out.items():
        say('  %-12s x = %s ; y = %s' % (lab, nice(z4red(x)), nice(z4red(y))))
        tot[0] += x; tot[1] += y
    say('  TOTAL       x = %s ; y = %s' % (nice(z4red(tot[0])), nice(z4red(tot[1]))))
    json.dump({lab: [str(x), str(y)] for lab, (x, y) in out.items()}, open(os.path.join(FW, 'd1_%s_groups_d%d.json' % (part, depth)), 'w'))
    say('done in %.0fs' % (time.time() - T0))
