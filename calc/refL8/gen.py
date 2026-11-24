"""Referee refL8: independent generator for the C2*S2 colour part of the two-loop
BMHV (and NDR) gluon two-point function G(p)G(-p) and three-gluon vertex
G(p)G(-p)G(0), p-hat = 0, general xi.  Written from scratch; imports nothing
from calc/trackL8 (or any worker directory).

Model: right-handed fermions, coupling i g gammabar^mu T^a P_R, fermion
propagator i k-slash/k^2 (d-dim), gluon propagator -i[g-(1-xi)ll/l^2]/l^2.
Every vertex on the fermion loop is barred and chiral, so P_R k-slash ... P_R
removes all hatted gammas: the BMHV trace is a 4-dim trace of barred loop
momenta, with d-dim denominators.  Barred loop momenta are reduced with the
rank-3 projection moments of moments.py (n = d-1 transverse space).

Diagrams are generated as all distinct cyclic orderings (first external leg
fixed) of the insertions on the fermion loop.  Colour factors are computed
from explicit SU(N) generator matrices (colour.py) and fitted to C2, C_A.
"""
import itertools, os, subprocess, re, sys, pickle
import sympy as sp
import moments
import colour

FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()
ep, xi, z3, z4, z5, L, ctS, ctV = sp.symbols('ep xi z3 z4 z5 L ctS ctV')

# ---------------------------------------------------------------- moments table
def moment_table_form():
    path = os.path.join(FW, 'mom_tab.h')
    if os.path.exists(path):
        return path
    tab = moments.table(3)
    lines = []
    for (a, b, c), v in sorted(tab.items()):
        v = sp.expand(v.subs({moments.r: 3, moments.n: 3 - 2 * ep}))
        P = sp.Poly(v, moments.Gkk, moments.Gkl, moments.Gll)
        terms = []
        for e, co in P.terms():
            co = sp.cancel(sp.together(co))
            num, den = sp.fraction(co)
            mono = '*'.join([f'GKK^{e[0]}'] * (e[0] > 0) + [f'GKL^{e[1]}'] * (e[1] > 0) + [f'GLL^{e[2]}'] * (e[2] > 0)) or '1'
            terms.append(f'+rat({sp.expand(num)},{sp.expand(den)})*{mono}'.replace('**', '^'))
        lines.append(f'id hm({a},{b},{c}) = ' + ''.join(terms) + ';')
    open(path, 'w').write('\n'.join(lines) + '\n')
    return path

def moment_w_table_form():
    path = os.path.join(FW, 'mom_w_tab.h')
    if os.path.exists(path):
        return path
    lines = []
    for al in range(7):
        for be in range(7 - al):
            for a in range(4):
                for b in range(4 - a):
                    for c in range(4 - a - b):
                        if al + be + 2 * (a + b + c) > 6 or (al + be) % 2:
                            continue
                        v = moments.moment_w(al, be, a, b, c, maxeta=1)
                        v = sp.expand(v.subs({moments.n: 3 - 2 * ep}))
                        if v == 0:
                            lines.append(f'id hm({al},{be},{a},{b},{c}) = 0;'); continue
                        P = sp.Poly(v, moments.Gkk, moments.Gkl, moments.Gll, moments.eta, moments.W2)
                        terms = []
                        for e, co in P.terms():
                            num, den = sp.fraction(sp.cancel(sp.together(co)))
                            mono = '*'.join(x for x in [f'GKK^{e[0]}' if e[0] else '', f'GKL^{e[1]}' if e[1] else '',
                                                        f'GLL^{e[2]}' if e[2] else '', f'eta^{e[3]}' if e[3] else '',
                                                        f'(QQ*eta*(1-eta))^{e[4]}' if e[4] else ''] if x) or '1'
                            terms.append(f'+rat({sp.expand(num)},{sp.expand(den)})*{mono}'.replace('**', '^'))
                        lines.append(f'id hm({al},{be},{a},{b},{c}) = ' + ''.join(terms) + ';')
    open(path, 'w').write('\n'.join(lines) + '\n')
    return path

# ---------------------------------------------------------------- vectors
def slash(mom, scheme):
    """mom = (ck, cl, cQ); returns FORM gamma string for the slash of the
    barred (BMHV) or full (NDR) momentum."""
    kv, lv, qv = {'B': ('kb', 'lb', 'Q'), 'E': ('kb', 'lb', 'pb'), 'N': ('k', 'l', 'Q')}[scheme]
    parts = []
    for c, v in zip(mom, (kv, lv, qv)):
        if c:
            parts.append(f'{c:+d}*g_(1,{v})')
    return '(' + ''.join(parts) + ')' if parts else '0'

# ---------------------------------------------------------------- diagrams
def sequences(items):
    """items: list of insertions; first one fixed; distinct orderings of rest."""
    first, rest = items[0], items[1:]
    seen = set(); out = []
    for perm in itertools.permutations(rest):
        if perm in seen:
            continue
        seen.add(perm)
        out.append((first,) + perm)
    return out


def build(seq, scheme):
    """Return dict with FORM integrand string (without projection), the
    Forcer vx string, mapping of k,l, the loop count."""
    n = len(seq)
    # assign internal gluon ends
    inflow = []
    nI = 0
    for it in seq:
        if it[0] in ('E', 'EV'):
            inflow.append((0, 0, it[2]))
        elif it[0] == 'I':
            nI += 1
            inflow.append((0, 1, 0) if nI == 1 else (0, -1, 0))
        else:
            inflow.append((0, 0, 0))
    loops = 2 if nI == 2 else 1
    # segment momenta: q_j after vertex j (j = 0..n-1); q_{n-1} = k
    q = []
    cur = (1, 0, 0)
    for j in range(n):
        cur = tuple(a + b for a, b in zip(cur, inflow[j]))
        q.append(cur)
    assert q[-1] == (1, 0, 0)
    nontriv = [j for j in range(n) if inflow[j] != (0, 0, 0)]
    # runs: segment j belongs to the run starting at the last nontrivial vertex <= j
    def run_start(j):
        jj = j
        while jj not in nontriv:
            jj = (jj - 1) % n
        return jj
    runs = sorted(set(run_start(j) for j in range(n)))
    pname = {rs: f'p{i + 1}' for i, rs in enumerate(runs)}
    pg = f'p{len(runs) + 1}'
    # vertex factors (trace order: V_n S_{n-1} ... V_1 S_n)
    vf = []
    nI = 0
    for j, it in enumerate(seq):
        if it[0] == 'E':
            vf.append(f'(i_*g_(1,{it[1]}))')
        elif it[0] == 'EV':
            vf.append(f'(i_*ctV*g_(1,{it[1]}))')
        elif it[0] == 'I':
            nI += 1
            vf.append('(i_*g_(1,al))' if nI == 1 else '(i_*g_(1,be))')
        elif it[0] == 'S':
            vf.append(f'(i_*ctS*{slash(q[j], scheme)})')
    sf = [f'(i_*{slash(q[j], scheme)}*DEN({run_start(j)}))' for j in range(n)]
    # trace = V_{n-1} S(q_{n-2}) V_{n-2} ... V_0 S(q_{n-1})  (against the arrow)
    string = []
    for j in reversed(range(n)):
        string.append(vf[j])
        string.append(sf[j - 1] if j > 0 else sf[n - 1])
    integrand = '*'.join(string)
    if loops == 2:
        lv = 'l' if scheme == 'N' else 'lb'
        integrand += f'*(-i_)*DEN(99)*(d_(al,be)-(1-xi)*{lv}(al)*{lv}(be)*DEN(99))'
    # Forcer vertices
    vx = []
    nI = 0
    for j in nontriv:
        args = []
        rin = run_start((j - 1) % n)
        args.append('-' + pname[rin])
        args.append('+' + pname[run_start(j)])
        it = seq[j]
        if it[0] in ('E', 'EV'):
            c = it[2]
            args.append(('-' if c > 0 else '+') + 'Q')
        else:
            nI += 1
            args.append(('-' if nI == 1 else '+') + pg)
        vx.append('vx(' + ','.join(a.lstrip('+') for a in args) + ')')
    kmap = pname[run_start(n - 1)]
    dens = {rs: pname[rs] for rs in runs}
    if loops == 2:
        dens[99] = pg
    return dict(integrand=integrand, vx='*'.join(vx), k=kmap, l=pg if loops == 2 else None,
                loops=loops, dens=dens, seq=seq)


# ---------------------------------------------------------------- projections
def projections(proc, scheme):
    if proc == 'GG' and scheme == 'E':
        return {'Pg': 'd_(mu,nu)', 'Ppp': 'pb(mu)*pb(nu)*iQQ*(1+eta)'}
    if proc == 'GG':
        return {'Pg': 'd_(mu,nu)', 'Ppp': 'Q(mu)*Q(nu)*iQQ'}
    return {'P1': 'd_(mu,nu)*Q(rho)', 'P2': 'd_(mu,rho)*Q(nu)', 'P3': 'd_(nu,rho)*Q(mu)',
            'P4': 'Q(mu)*Q(nu)*Q(rho)*iQQ'}


def form_program(name, exprs, scheme):
    """exprs: list of (ename, coefficient string, diagram dict, projection)."""
    tab = moment_table_form()
    dim = 'D' if scheme == 'N' else '4'
    out = [HDR, '#include- forcer.h', 'PolyRatFun rat;',
           'S xi, ctS, ctV, QQ, iQQ, PKK, PKL, PLL, GKK, GKL, GLL, D, n1, n2, n3;',
           'S eta, WK, WL, n4, n5;', 'V kb, lb, k, l, pb;', 'CF DEN, hm;']
    out.append(f'I mu={dim}, nu={dim}, rho={dim}, al={dim}, be={dim};')
    for en, coef, dg, pr in exprs:
        out.append(f'L {en} = ({coef})*({pr})*{dg["integrand"]};')
    out.append('tracen,1;' if scheme == 'N' else 'trace4,1;')
    out.append('.sort')
    if scheme == 'B':
        out += ['id kb.Q = k.Q;', 'id lb.Q = l.Q;', 'id Q.Q = QQ;',
                'id kb.kb = k.Q^2*iQQ + PKK;', 'id kb.lb = k.Q*l.Q*iQQ + PKL;',
                'id lb.lb = l.Q^2*iQQ + PLL;', '.sort', 'multiply hm(0,0,0);',
                'repeat id PKK*hm(n1?,n2?,n3?) = hm(n1+1,n2,n3);',
                'repeat id PKL*hm(n1?,n2?,n3?) = hm(n1,n2+1,n3);',
                'repeat id PLL*hm(n1?,n2?,n3?) = hm(n1,n2,n3+1);', '.sort',
                f'#include- {tab}', '.sort',
                'id GKK = k.k - k.Q^2*iQQ;', 'id GKL = k.l - k.Q*l.Q*iQQ;',
                'id GLL = l.l - l.Q^2*iQQ;', '.sort']
    elif scheme == 'E':
        tabw = moment_w_table_form()
        out += ['id kb.pb = k.Q*(1-eta) + WK;', 'id lb.pb = l.Q*(1-eta) + WL;', 'id pb.pb = QQ*(1-eta);',
                'id kb.kb = k.Q^2*iQQ*(1-eta) + 2*k.Q*iQQ*WK + PKK;',
                'id kb.lb = k.Q*l.Q*iQQ*(1-eta) + k.Q*iQQ*WL + l.Q*iQQ*WK + PKL;',
                'id lb.lb = l.Q^2*iQQ*(1-eta) + 2*l.Q*iQQ*WL + PLL;',
                'if (count(eta,1) > 1) discard;', '.sort', 'multiply hm(0,0,0,0,0);',
                'repeat id WK*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1+1,n2,n3,n4,n5);',
                'repeat id WL*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2+1,n3,n4,n5);',
                'repeat id PKK*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2,n3+1,n4,n5);',
                'repeat id PKL*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2,n3,n4+1,n5);',
                'repeat id PLL*hm(n1?,n2?,n3?,n4?,n5?) = hm(n1,n2,n3,n4,n5+1);', '.sort',
                f'#include- {tabw}', 'if (count(eta,1) > 1) discard;', '.sort',
                'id GKK = k.k - k.Q^2*iQQ;', 'id GKL = k.l - k.Q*l.Q*iQQ;',
                'id GLL = l.l - l.Q^2*iQQ;', 'id Q.Q = QQ;', '.sort']
    else:
        out += ['id Q.Q = QQ;', 'id D = rat(4-2*ep,1);', '.sort']
    # Minkowski -> Euclidean: every dot product flips sign
    out += ['id k.k = -k.k;', 'id k.l = -k.l;', 'id l.l = -l.l;', 'id k.Q = -k.Q;',
            'id l.Q = -l.Q;', 'id QQ = -1;', 'id iQQ = -1;', '.sort']
    # per expression: denominators, momentum map, topology
    for en, coef, dg, pr in exprs:
        stm = []
        for key, pn in dg['dens'].items():
            stm.append(f'id DEN({key}) = -1/{pn}.{pn};')
        stm.append(f'id k = {dg["k"]};')
        if dg['l']:
            stm.append(f'id l = {dg["l"]};')
        stm.append(f'multiply {dg["vx"]}*i_^{dg["loops"]};')
        out.append('if (expression(' + en + '));')
        out += ['  ' + s for s in stm]
        out.append('endif;')
    out.append('.sort')
    out.append('#call Forcer(msbarexpand=3)')
    out.append('.sort')
    out.append('Format nospaces;')
    out.append('Format 255;')
    for en, coef, dg, pr in exprs:
        out.append(f'#write <{name}.res> "{en}=%E;", {en}')
    out.append('.end')
    path = os.path.join(FW, name + '.frm')
    open(path, 'w').write('\n'.join(out) + '\n')
    return path


def run_form(name):
    res = os.path.join(FW, name + '.res')
    if os.path.exists(res):
        os.remove(res)
    p = subprocess.run([FORM, '-p', FORCER, name + '.frm'], cwd=FW, capture_output=True, text=True)
    if p.returncode != 0 or not os.path.exists(res):
        open(os.path.join(FW, name + '.log'), 'w').write(p.stdout + p.stderr)
        raise RuntimeError('FORM failed for ' + name)
    txt = open(res).read().replace('\n', '')
    out = {}
    for m in re.finditer(r'(\w+)=([^;]*);', txt):
        s = m.group(2).replace('^', '**').replace('i_', 'I')
        out[m.group(1)] = sp.sympify(s, locals={'ep': ep, 'xi': xi, 'z3': z3, 'z4': z4,
                                                 'z5': z5, 'ctS': ctS, 'ctV': ctV, 'I': sp.I})
    return out
