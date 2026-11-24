"""Referee J4e: independent direct d-dim evaluation (FORM 4.3.1 + Forcer as the scalar integrator) of open-line
Ward-violation graphs at p != 0.  Nothing imported from calc/trackJ4d or calc/trackJ4e.

Feynman rules (Minkowski; my derivation, see referee report):
  vertex i gbar^a ; fermion -i vbar-slash / D_v,  D_v = -v^2 ; photon  i gbar/D_K + i (1-xi) Kbar Kbar / D_K^2 ;
  i per explicit loop (measure e^{ep gE} d^dk/(i pi^{d/2}) -> Euclidean d^dk_E/pi^{d/2} e^{ep gE} = Forcer's).
  zero-momentum current site on fermion line v:  -i vhat^2 gbar^mu/(v^2)^2 = i gbar^mu (1/D_v + vbar^2/D_v^2).
  Bubble (my tensor reduction, rpipe docstring of bubble()):  i Pi_b^{cd}(K) = -i G11 (K_E^2)^{-ep}/(3-2ep)
        x [ 2(1-ep) (gbar Kbar^2 - Kbar Kbar) + gbar (ep Kbar^2 + Khat^2) ],
  and Forcer's ex(K) = ep G11 (K_E^2)^{-ep} (checked in exnorm / fw/t0.frm), so G11 (K^2)^{-ep} = ex(K)/ep.
  Pi_ct = -K[i Pi_b] + F = (i/(3ep)) (2 T + gbar Khat^2) + (i/3) gbar Kbar^2.
Wick: every Minkowski dot a.b -> -(a.b)_E;  D_v -> v_E^2;  Q = p_E, Q^2 = 1, -p^2 = 1;  ln(-p^2) = L restored
from the scaling (-p^2)^{-n ep}, n = explicit loops + ex insertions.
Bar algebra: k_E = X_k Q + kbar_perp + khat, with X_k = k.Q; bar-perp Gram T_ab; the moments of T over O(d-1)
are from wmom.py (Wishart generating functions, rank 3 inside N = 3 - 2 ep) and are expressed through the full
perp Gram U_ab = a.b - X_a X_b.
Projections of the amputated A^mu:  P1 = tr4[gbar_mu A^mu]/(16 i) = x + y/4 ;  P2 = tr4[pbar-slash p.A]/(4 i pbar^2) = x + y.
"""
import os, sys, json, subprocess, hashlib, time, itertools
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import wmom

FORM = os.environ.get('RP_FORM', os.path.expanduser('~/opt/form/bin/form'))
FORCER = os.environ.get('RP_FORCER', os.path.expanduser('~/opt/src/forcer'))
FW = os.path.join(HERE, 'fw'); os.makedirs(FW, exist_ok=True)
HDR = open(os.path.join(FW, 'hdr.txt')).read()
ep, xi, L = sp.symbols('ep xi L')
I = sp.I


def say(*a): print(*a, flush=True)


# ---------------------------------------------------------------- moment table as FORM id statements
def momtable(maxdeg=int(os.environ.get('RP_MAXDEG', '12'))):
    fn = os.path.join(FW, 'mom_%d.h' % maxdeg)
    if os.path.exists(fn): return fn
    N, r = sp.Symbol('N'), sp.Symbol('r')
    lines = []
    for dk in range(0, maxdeg + 1):
        for dl in range(0, maxdeg + 1):
            if dk + dl > maxdeg: continue
            T = wmom.table(dk, dl, N, 3)
            for (a, b, c), row in T.items():
                terms = []
                for (al, be, ga), C in row.items():
                    C = sp.factor(C.subs(N, 3 - 2*ep))
                    if C == 0: continue
                    nu, de = sp.fraction(sp.together(C))
                    terms.append('rat(%s,%s)*Ukk^%d*Ull^%d*Ukl^%d' % (sp.expand(nu), sp.expand(de), al, be, ga))
                lines.append('id MOM(%d,%d,%d) = %s;' % (a, b, c, ' + '.join(terms) if terms else '0'))
    open(fn, 'w').write('\n'.join(lines).replace('**', '^') + '\n')
    return fn


# ---------------------------------------------------------------- integrand construction
# momenta are dicts over {'k','l','p'}; bar vectors kb, lb, pb
BV = {'k': 'kb', 'l': 'lb', 'p': 'pb'}
FM = {'k': 'p1', 'l': 'p2', 'p': 'Q'}


def bvec(m, ind=None):
    if ind is None:   # slash
        return '(' + '+'.join('(%d)*g_(1,%s)' % (c, BV[v]) for v, c in m.items() if c) + ')'
    return '(' + '+'.join('(%d)*%s(%s)' % (c, BV[v], ind) for v, c in m.items() if c) + ')'


def bdot(m1, m2):
    return '(' + '+'.join('(%d)*%s.%s' % (c1*c2, BV[a], BV[b]) for a, c1 in m1.items() for b, c2 in m2.items() if c1 and c2) + ')'


def edot(m1, m2):
    """Euclidean full d-dim dot product in Forcer momenta"""
    return '(' + '+'.join('(%d)*%s.%s' % (c1*c2, FM[a], FM[b]) for a, c1 in m1.items() for b, c2 in m2.items() if c1 and c2) + ')'


class Piece:
    """an amputated open-line amplitude.  chain: list of elements, outgoing end first:
        ('V', idx)            i gbar^idx
        ('S', mom, den)       -i vbar-slash / D   (den = FORM denominator name, e.g. 'p3')
        ('SITE', mom, den)    current site  i gbar^mu (1/D + vbar^2/D^2)
        ('CV',)               i gbar^mu  (current-type vertex of a vertex subgraph, zero momentum)
        ('MV',)               gbar^mu    (unit coefficient)
        ('SL', mom)           vbar-slash (unit coefficient)
        ('G', idx)            gbar^idx   (unit coefficient)
    photons: list of (i1, i2, mom, den, kind) kind in None|'b'|'ct'.
    vx: Forcer vertex string; nloops: explicit loops."""
    def __init__(self, chain, photons, vx, nloops):
        self.chain, self.photons, self.vx, self.nloops = chain, photons, vx, nloops

    def nex(self): return sum(1 for ph in self.photons if ph[4] == 'b')

    def form_line(self, proj):
        cur = 'mu' if proj == 'P1' else 'pb'
        out = ['g_(1,%s)' % cur]
        for el in self.chain:
            t = el[0]
            if t == 'V': out.append('i_*g_(1,%s)' % el[1])
            elif t == 'S': out.append('(-i_)*%s/%s.%s' % (bvec(el[1]), el[2], el[2]))
            elif t == 'SITE': out.append('i_*g_(1,%s)*(1/%s.%s + %s/%s.%s^2)' % (cur, el[2], el[2], bdot(el[1], el[1]), el[2], el[2]))
            elif t == 'CV': out.append('i_*g_(1,%s)' % cur)
            elif t == 'MV': out.append('g_(1,%s)' % cur)
            elif t == 'SL': out.append(bvec(el[1]))
            elif t == 'G': out.append('g_(1,%s)' % el[1])
            else: raise ValueError(el)
        return '*'.join(out)

    def form_photon(self, ph, n):
        a, b, K, den, kind = ph
        D = '%s.%s' % (den, den)
        def prop(x, y):
            return '(i_*d_(%s,%s)/%s + i_*(1-xi)*%s*%s/%s^2)' % (x, y, D, bvec(K, x), bvec(K, y), D)
        if kind is None: return prop(a, b)
        c1, c2 = 'c%d' % n, 'e%d' % n
        KK = bdot(K, K)                             # Minkowski Kbar^2
        KH = '(-%s-%s)' % (D, KK)                   # Minkowski Khat^2 = K^2 - Kbar^2, K^2 = -K_E^2
        T = '(d_(%s,%s)*%s-%s*%s)' % (c1, c2, KK, bvec(K, c1), bvec(K, c2))
        if kind == 'b':
            pi = '(-i_*ex(%s)*rat(1,ep*(3-2*ep))*(rat(2-2*ep,1)*%s + d_(%s,%s)*(ep*%s + %s)))' % (den, T, c1, c2, KK, KH)
        else:
            pi = '(i_*rat(1,3*ep)*(2*%s + d_(%s,%s)*%s) + i_*rat(1,3)*d_(%s,%s)*%s)' % (T, c1, c2, KH, c1, c2, KK)
        return '%s*%s*%s' % (prop(a, c1), pi, prop(c2, b))

    def expr(self, proj):
        s = self.form_line(proj)
        for n, ph in enumerate(self.photons):
            s += '*' + self.form_photon(ph, n)
        return s

    def key(self):
        return json.dumps([self.chain, self.photons, self.vx, self.nloops], sort_keys=True)


def program(pc, depth, tag, projs=('P1', 'P2')):
    mt = momtable()
    o = [HDR, '#include- forcer.h', 'V kb,lb,pb;', 'S xi,Xk,Xl,Tkk,Tkl,Tll,Ukk,Ukl,Ull;', 'CF MOM;',
         'I mu=4,a1=4,a2=4,a3=4,a4=4,c0=4,e0=4,c1=4,e1=4;', 'PolyRatFun rat;']
    for proj in projs:
        o.append('L %s = %s;' % (proj, pc.expr(proj)))
    o += ['trace4,1;', 'contract;', '.sort',
          # Minkowski bar dots -> Euclidean:  a.b -> -(a.b)_E ;  kbar_E = Xk Q + kperp
          'id kb.kb = -(Xk^2+Tkk);', 'id kb.lb = -(Xk*Xl+Tkl);', 'id lb.lb = -(Xl^2+Tll);',
          'id kb.pb = -Xk;', 'id lb.pb = -Xl;', 'id pb.pb = -1;', '.sort',
          'multiply Tkk*Tll*Tkl;', 'id Tkk^n1?*Tll^n2?*Tkl^n3? = MOM(n1-1,n2-1,n3-1);',
          '#include- %s' % mt, '.sort',
          'if (count(MOM,1)) exit "moment table too small";',
          'id Ukk = p1.p1 - Xk^2;', 'id Ukl = p1.p2 - Xk*Xl;', 'id Ull = p2.p2 - Xl^2;',
          'id Xk = p1.Q;', 'id Xl = p2.Q;',
          'multiply %s;' % pc.vx, '.sort', 'PolyRatFun;',
          '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep;', '.sort']
    for proj in projs:
        o.append('#write <%s_%s.res> "(%%E)", %s' % (tag, proj, proj))
    o.append('.end')
    return '\n'.join(o) + '\n'


def run(pc, acc=0, name='', extra=1, projs=('P1', 'P2')):
    """returns {'P1','P2'} Laurent polynomials (with L) exact through ep^acc."""
    nL = pc.nloops + pc.nex()
    depth = nL + acc + extra
    h = hashlib.sha1((pc.key() + str(depth) + str(projs)).encode()).hexdigest()[:12]
    tag = 'r_' + h
    cache = os.path.join(FW, tag + '.json')
    if os.path.exists(cache):
        raw = {k: sp.sympify(v, locals={'ep': ep, 'xi': xi}) for k, v in json.load(open(cache)).items()}
    else:
        t0 = time.time()
        open(os.path.join(FW, tag + '.frm'), 'w').write(program(pc, depth, tag, projs))
        r = subprocess.run([FORM, '-p', FORCER, '-q', tag + '.frm'], cwd=FW, capture_output=True, text=True)
        raw = {}
        for proj in projs:
            fn = os.path.join(FW, '%s_%s.res' % (tag, proj))
            if r.returncode != 0 or not os.path.exists(fn):
                raise RuntimeError('FORM failed %s %s\n%s\n%s' % (name, tag, r.stdout[-3000:], r.stderr[-1000:]))
            txt = open(fn).read().replace('\n', '').replace(' ', '').replace('^', '**').replace('i_', 'I')
            raw[proj] = sp.sympify(txt, locals={'ep': ep, 'xi': xi, 'I': sp.I})
            os.remove(fn)
        json.dump({k: str(v) for k, v in raw.items()}, open(cache, 'w'))
        say('    [%s %s n=%d depth=%d %.1fs]' % (name, tag, nL, depth, time.time() - t0))
    pre = I**pc.nloops
    lg = sp.series(sp.exp(-nL*ep*L), ep, 0, acc + 6).removeO()
    out = {}
    if 'P1' in raw: out['P1'] = trunc(sp.expand(raw['P1']*pre/(16*I)*lg), acc)
    if 'P2' in raw: out['P2'] = trunc(sp.expand(raw['P2']*pre/(4*I*(-1))*lg), acc)
    return out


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


def xy(P):
    return sp.expand((4*P['P1'] - P['P2'])/3), sp.expand(4*(P['P2'] - P['P1'])/3)


def add(*Ps):
    return {k: sp.expand(sum(P[k] for P in Ps)) for k in ('P1', 'P2')}


def scale(P, c, acc=0):
    return {k: trunc(sp.expand(c*v), acc) for k, v in P.items()}


def show(e, lo=-3, hi=0):
    e = sp.expand(e)
    return ' + '.join('(%s)*ep^%d' % (sp.factor(e.coeff(ep, kk)), kk) for kk in range(lo, hi + 1) if e.coeff(ep, kk) != 0) or '0'
