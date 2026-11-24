"""Track J4e: direct d-dimensional (FORM 4.3.1 + Forcer) evaluation of open-line Ward-violation graphs at p != 0.
New code: nothing is imported from calc/trackJ4d (or any other track); the bar-moment table is barmom2.py here.

Feynman rules (Minkowski, BMHV right-handed, abelian; the conventions stated in trackB_threeloop_weights.tex):
  vertex i gbar^a; fermion i sbar-slash/s^2 = -i sbar-slash/D_s; photon -i[gbar - (1-xi) Kbar Kbar/K^2]/K^2
  = i gbar/D_K + i (1-xi) Kbar Kbar/D_K^2;  D_v = -v^2;  loop factor i per loop (measure e^{ep gE} d^dk/(i pi^{d/2}));
  zero-momentum current site on a fermion line v (replaces its propagator):  -i vhat^2 gbar^mu/(v^2)^2
  = i gbar^mu/D_v + i vbar^2 gbar^mu/D_v^2   (vhat^2 = v^2 - vbar^2);
  kinetic counterterm i c sbar-slash, missing (own-violation) vertex -i c gbar^mu, vertex counterterm c gbar^a.
  One-loop Weyl bubble (closed right-handed loop -1/2 tr4, loop factor i), derived in the note (Sec. 3):
    i Pi_b^{ab}(K) = -2i N(ep) (-K^2)^{-ep} [ 2(gbar Kbar^2 - Kbar Kbar) + gbar (ep Kbar^2 + Khat^2)/(1-ep) ],
    N = e^{ep gE} Gamma(ep) Gamma(2-ep)^2/Gamma(4-2ep) = G(1,1) (1-ep)/(2(3-2ep)),
  and Forcer's insertion ex(K) = ep G(1,1) (K_E^2)^{-ep} (checked in fw/cal.frm), so
    i Pi_b = -i ex(K) [ (2-2ep)/(ep(3-2ep)) (gbar Kbar^2 - Kbar Kbar) + gbar Kbar^2/(3-2ep) + gbar Khat^2/(ep(3-2ep)) ].
  Photon counterterms (-K of i Pi_b, at d-dim K) and the finite restoring term:
    i Pi_ct = (2i/(3ep))(gbar Kbar^2 - Kbar Kbar) + (i/(3ep)) gbar Khat^2 + (i/3) gbar Kbar^2,  Pi_R = b + ct.
Wick rotation: k^0 = i k^4 for all momenta (p too); d^dk/(i pi^{d/2}) -> d^dk_E/pi^{d/2} (Forcer's measure with
e^{ep gE} per loop, fw/cal.frm); every Minkowski dot product a.b -> -(a.b)_E, D_v -> v_E^2.  The external p is
four-dimensional; Q = p_E with Q.Q = 1, i.e. -p^2 = 1; the dependence on L = ln(-p^2) is restored from the scaling
(-p^2)^{-n ep} of an n-loop piece (n counts the ex insertions).  Bar dot products (Euclidean):
  kbar.kbar = X_k^2 + tkk, kbar.lbar = X_k X_l + tkl, kbar.p = X_k (X_k = k.Q), with tbar moments from barmom2.
Projections: P1 = tr4[gbar_mu A^mu]/(16 i) = x + y/4,  P2 = tr4[pbar-slash p_mu A^mu]/(4 i pbar^2) = x + y,
where A^mu is the amputated Ward-violation amplitude (product of the factors above, times i per explicit loop).
"""
import os, sys, json, subprocess, hashlib, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import barmom2

FORM = os.environ.get('J4E_FORM', os.path.expanduser('~/opt/form/bin/form'))
FORCER = os.environ.get('J4E_FORCER', os.path.expanduser('~/opt/src/forcer'))
FW = os.path.join(HERE, 'fw')
os.makedirs(FW, exist_ok=True)
WS = os.environ.get('J4E_WS', '100M')
HDR = """#-
#: WorkSpace %s
#: MaxTermSize 300K
#: LargeSize 30M
#: SmallSize 5M
#: SmallExtension 10M
#: TermsInSmall 100K
#: SubLargeSize 5M
#: SubSmallSize 1M
#: SubSmallExtension 2M
#: SubTermsInSmall 10K
#: ScratchSize 10M
#: HideSize 10M
#: Threads 1""" % WS
TABDEG = int(os.environ.get('J4E_TABDEG', '6'))
ep, xi, L = sp.symbols('ep xi L')
I = sp.I
T0 = time.time()


def say(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ topologies
# line labels are Forcer momenta; the photon loop momenta are k = p1 and (two loops) l = p2.
TOPO = {
    'one':   dict(vx='vx(Q,-p1,-p2)*vx(p2,p1,-Q)', k='p1', l=None,
                  lines={'K': 'p1', 'S': 'p2'}),
    'cross': dict(vx='vx(Q,-p1,-p3)*vx(p3,-p2,-p4)*vx(p4,p1,-p5)*vx(p5,p2,-Q)', k='p1', l='p2',
                  lines={'K': 'p1', 'L': 'p2', 'S1': 'p3', 'S2': 'p4', 'S3': 'p5'}),
    'rain':  dict(vx='vx(Q,-p1,-p3)*vx(p3,-p2,-p4)*vx(p4,p2,-p5)*vx(p5,p1,-Q)', k='p1', l='p2',
                  lines={'K': 'p1', 'L': 'p2', 'S1': 'p3', 'S2': 'p4', 'S3': 'p5'}),
}
BV = {'k': 'kb', 'l': 'lb', 'p': 'pb'}


def slash(m):
    return '(' + '+'.join('(%d)*g_(1,%s)' % (c, BV[v]) for v, c in m.items() if c) + ')'


def vecc(m, ind):
    return '(' + '+'.join('(%d)*%s(%s)' % (c, BV[v], ind) for v, c in m.items() if c) + ')'


def dotm(m1, m2):
    t = ['(%d)*%s.%s' % (c1*c2, BV[a], BV[b]) for a, c1 in m1.items() for b, c2 in m2.items() if c1 and c2]
    return '(' + '+'.join(t) + ')'


# ------------------------------------------------------------------ the integrand of one piece
def photon_str(a, b, K, lab, dress, tag):
    """photon from index a to b with loop momentum K (dict), Forcer line lab.  dress: None, 'b', 'ct', 'R'."""
    D = '1/%s.%s' % (lab, lab)
    def prop(x, y):
        return '(i_*d_(%s,%s)*%s + i_*(1-xi)*%s*%s*%s^2)' % (x, y, D, vecc(K, x), vecc(K, y), D)
    if dress is None:
        return prop(a, b)
    c1, c2 = 'c%s1' % tag, 'c%s2' % tag
    KK = dotm(K, K)
    KH = '(-%s.%s-%s)' % (lab, lab, KK)               # Khat^2 = K^2 - Kbar^2,  K^2 = -K_E^2
    T = '(d_(%s,%s)*%s-%s*%s)' % (c1, c2, KK, vecc(K, c1), vecc(K, c2))
    pib = ('(-i_*ex(%s)*(rat(2-2*ep,ep*(3-2*ep))*%s + rat(1,3-2*ep)*d_(%s,%s)*%s + rat(1,ep*(3-2*ep))*d_(%s,%s)*%s))'
           % (lab, T, c1, c2, KK, c1, c2, KH))
    pict = ('(i_*rat(2,3*ep)*%s + i_*rat(1,3*ep)*d_(%s,%s)*%s + i_*rat(1,3)*d_(%s,%s)*%s)'
            % (T, c1, c2, KH, c1, c2, KK))
    pi = {'b': pib, 'ct': pict, 'R': '(%s+%s)' % (pib, pict)}[dress]
    return '%s*%s*%s' % (prop(a, c1), pi, prop(c2, b))


def line_str(elems, topo, proj):
    """open fermion line, outgoing end first.  elems:
       ('V', a)            i gbar^a
       ('S', lab, m)       -i mbar-slash/D_lab
       ('SITE', lab, m)    current site (direct mode)
       ('SL', m)           mbar-slash (unit coefficient; the caller multiplies by -K[Sigma] etc.)
       ('G', a)            gbar^a (unit coefficient vertex counterterm)
       ('MV',)             gbar^mu (unit coefficient: missing vertex / bare current)."""
    lines = TOPO[topo]['lines']
    cur = 'mu' if proj == 'P1' else 'pb'
    out = ['g_(1,%s)' % cur]
    for el in elems:
        if el[0] == 'V':
            out.append('i_*g_(1,%s)' % el[1])
        elif el[0] == 'S':
            D = '1/%s.%s' % (lines[el[1]], lines[el[1]])
            out.append('(-i_)*%s*%s' % (slash(el[2]), D))
        elif el[0] == 'SITE':
            D = '1/%s.%s' % (lines[el[1]], lines[el[1]])
            out.append('i_*g_(1,%s)*(%s + %s*%s^2)' % (cur, D, dotm(el[2], el[2]), D))
        elif el[0] == 'SL':
            out.append(slash(el[1]))
        elif el[0] == 'G':
            out.append('g_(1,%s)' % el[1])
        elif el[0] == 'MV':
            out.append('g_(1,%s)' % cur)
        elif el[0] == 'CV':                     # current-type vertex i gbar^mu of a vertex subgraph
            out.append('i_*g_(1,%s)' % cur)
        else:
            raise ValueError(el)
    return '*'.join(out)


def piece_expr(spec, proj):
    """spec: dict(topo, elems, photons=[(a, b, K, linekey, dress)], nloops)."""
    topo = spec['topo']; lines = TOPO[topo]['lines']
    s = line_str(spec['elems'], topo, proj)
    for i, (a, b, K, lk, dress) in enumerate(spec['photons']):
        s += '*' + photon_str(a, b, K, lines[lk], dress, str(i))
    return s


def nloops_total(spec):
    return spec['nloops'] + sum(1 for ph in spec['photons'] if ph[4] in ('b', 'R'))


# ------------------------------------------------------------------ FORM program
def program(spec, depth, tag):
    topo = TOPO[spec['topo']]
    k, l = topo['k'], topo['l']
    o = [HDR, '#include- forcer.h', 'V kb,lb,pb;', 'S xi,Xk,Xl,tkk,tkl,tll,Tkk,Tkl,Tll;',
         'I mu=4,a1=4,a2=4,a3=4,a4=4,c01=4,c02=4,c11=4,c12=4,al=4;',
         barmom2.table(TABDEG, os.path.join(FW, 'bm2_%d.txt' % TABDEG)),
         'PolyRatFun rat;']
    for proj in ('P1', 'P2'):
        o.append('L %s = %s;' % (proj, piece_expr(spec, proj)))
    o += ['trace4,1;', 'contract;', '.sort',
          'id kb.kb = -(Xk^2+tkk);', 'id kb.lb = -(Xk*Xl+tkl);', 'id lb.lb = -(Xl^2+tll);',
          'id kb.pb = -Xk;', 'id lb.pb = -Xl;', 'id pb.pb = -1;', '.sort',
          'multiply tkk*tkl*tll;',
          'id tkk^n1?*tkl^n2?*tll^n3? = BM(n1-1,n2-1,n3-1);', '.sort',
          'if (count(BM,1)) exit "bar-moment table degree too small";',
          'id Tkk = %s.%s - Xk^2;' % (k, k)]
    if l:
        o += ['id Tkl = %s.%s - Xk*Xl;' % (k, l), 'id Tll = %s.%s - Xl^2;' % (l, l), 'id Xl = %s.Q;' % l]
    else:
        o += ['if (count(Tkl,1,Tll,1,Xl,1)) exit "l-dependence in a one-loop piece";']
    o += ['id Xk = %s.Q;' % k, 'multiply %s;' % topo['vx'], '.sort', 'PolyRatFun;',
          '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep;', '.sort']
    for proj in ('P1', 'P2'):
        o.append('#write <%s_%s.res> "(%%E)", %s' % (tag, proj, proj))
    o.append('.end')
    return '\n'.join(o) + '\n'


def run_piece(spec, acc=0, name='x'):
    """returns dict proj -> sympy Laurent polynomial in ep (with L restored), accurate through ep^acc, of the
    projection P1 or P2 (normalised, i^nloops included).  A photon dressed with Pi_R is split into its bubble
    (n + 1 loops, scaling (-p^2)^{-(n+1) ep}) and counterterm (n loops) pieces, run separately."""
    import itertools as _it
    idx = [i for i, ph in enumerate(spec['photons']) if ph[4] == 'R']
    tot = None
    for choice in _it.product(('b', 'ct'), repeat=len(idx)):
        ph = list(spec['photons'])
        for i, c in zip(idx, choice):
            ph[i] = tuple(ph[i][:4]) + (c,)
        sp_ = dict(spec, photons=ph)
        r = run_single(sp_, acc, name + ('/' + ''.join(choice) if choice else ''))
        tot = r if tot is None else {k_: sp.expand(tot[k_] + r[k_]) for k_ in r}
    return tot


def run_single(spec, acc=0, name='x'):
    n = nloops_total(spec)
    dressed = any(ph[4] for ph in spec['photons'])
    depth = n + acc + (1 if dressed else 0)
    key = json.dumps([spec['topo'], spec['elems'], spec['photons'], spec['nloops'], depth, TABDEG], sort_keys=True)
    h = hashlib.sha1(key.encode()).hexdigest()[:12]
    tag = 'pc_%s' % h
    cache = os.path.join(FW, tag + '.json')
    if os.path.exists(cache):
        raw = {k_: sp.sympify(v, locals={'i_': sp.I, 'ep': ep, 'xi': xi}) for k_, v in json.load(open(cache)).items()}
    else:
        t0 = time.time()
        open(os.path.join(FW, tag + '.frm'), 'w').write(program(spec, depth, tag))
        r = subprocess.run([FORM, '-p', FORCER, '-q', tag + '.frm'], cwd=FW, capture_output=True, text=True)
        raw = {}
        for proj in ('P1', 'P2'):
            fn = os.path.join(FW, '%s_%s.res' % (tag, proj))
            if r.returncode != 0 or not os.path.exists(fn):
                raise RuntimeError('FORM failed %s (%s)\n%s\n%s' % (name, tag, r.stdout[-3000:], r.stderr[-2000:]))
            txt = open(fn).read().replace('\n', '').replace(' ', '').replace('^', '**')
            raw[proj] = sp.sympify(txt, locals={'ep': ep, 'xi': xi, 'i_': sp.I})
            os.remove(fn)
        json.dump({k_: str(v) for k_, v in raw.items()}, open(cache, 'w'))
        say('    [%s %s: n=%d depth=%d, %.1fs]' % (name, tag, n, depth, time.time() - t0))
    pre = I**spec['nloops']
    lg = sp.series(sp.exp(-n*ep*L), ep, 0, acc + 6).removeO()
    out = {}
    for proj, v in raw.items():
        nrm = 16*I if proj == 'P1' else 4*I*(-1)
        out[proj] = trunc(sp.expand(v*pre/nrm*lg), acc)
    return out


def trunc(e, order):
    e = sp.expand(e)
    return sp.Add(*[t for t in sp.Add.make_args(e) if edeg(t) <= order])


def edeg(t):
    for f in sp.Mul.make_args(t):
        if f == ep: return 1
        if f.is_Pow and f.base == ep: return int(f.exp)
    return 0


def pole(e):
    e = sp.expand(e)
    return sp.Add(*[t for t in sp.Add.make_args(e) if edeg(t) < 0])


def xy(P):
    return sp.expand((4*P['P1'] - P['P2'])/3), sp.expand(4*(P['P2'] - P['P1'])/3)


def show(e, lo=-3, hi=0):
    e = sp.expand(e)
    return ' + '.join('(%s)*ep^%d' % (sp.factor(e.coeff(ep, kk)), kk) for kk in range(lo, hi + 1)
                      if e.coeff(ep, kk) != 0) or '0'
