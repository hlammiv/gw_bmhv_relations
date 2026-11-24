"""refJ4c r2: own FORM/Forcer generator for the DIRECT evaluation of the BMHV spectator-current Ward violation
X^mu = W^mu / i,  W = V_B(p,p) - dA/dp  (A = amputated 1PI two-point amplitude), at p != 0, Euclidean p^2 = 1.
Nothing is imported from calc/trackJ4c (or any worker code).  Feynman rules: Peskin-Schroeder, Minkowski,
fermion-gluon vertex i g gammabar^mu t^a P_R, B vertex i gammabar^mu P_R, S = i kslash/k^2 (full d-dim),
gluon -i[g-(1-xi)kk/k^2]/k^2, three-gluon g f^{abc}[...] (all momenta incoming).  Colour factors are applied
in r3_combine.py.  Each loop: factor i (int d^dk/(2pi)^d -> i e^{eps gE} int d^dk_E/pi^{d/2}, MSbar coupling).
Projections: P1 = tr(gbar_mu X^mu)/8 = x + y/4 ; P2 = tr(pslash p_mu X^mu)/(2 p^2) = x + y.
Usage: python3 -I r2_gen.py <jobset> ; writes fw/<jobset>.frm, runs FORM+Forcer, writes fw/<jobset>.res"""
import sys, os, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
DENS = ['dK', 'dL', 'dPK', 'dPKL', 'dPL', 'dKL', 'dKmL']

def S(c, den):
    return ('S', c, den)

def seq_terms(seq, site, tok):
    """seq: list of items, 'vertex' strings 'dX' or ('S',c,den).  site: index of the S item that carries the
    Ward insertion (or None).  tok: SITE token.  Returns list of (coef, tokenlist)."""
    terms = [('1', [])]
    for i, it in enumerate(seq):
        new = []
        if isinstance(it, str):          # chiral gauge vertex  i gbar^d P_R
            for c, t in terms:
                new.append(('(%s)*i_' % c, t + [it, 'PR']))
        elif it[0] == 'S':
            c3 = 'SLF(%d,%d,%d)' % it[1]
            den = it[2]
            if i == site:
                for c, t in terms:
                    new.append(('(%s)*i_^3*%s^2' % (c, den), t + [c3, tok, 'PR', c3]))
                    new.append(('(%s)*(-i_^3)*%s^2' % (c, den), t + [c3, tok, c3]))
            else:
                for c, t in terms:
                    new.append(('(%s)*i_*%s' % (c, den), t + [c3]))
        elif it[0] == 'RAW':             # raw token block with coefficient
            for c, t in terms:
                new.append(('(%s)*(%s)' % (c, it[1]), t + it[2]))
        terms = new
    return terms

def gp(a, b, mom, momb, den):
    """gluon propagator, index a on fermion side (bar), b internal (d-dim) or bar."""
    return '(-i_)*(d_(%s,%s)-(1-xi)*%s(%s)*%s(%s)*%s)*%s' % (a, b, momb, a, mom, b, den, den)

def gpff(a, b, momb, den):
    return '(-i_)*(d_(%s,%s)-(1-xi)*%s(%s)*%s(%s)*%s)*%s' % (a, b, momb, a, momb, b, den, den)

def gpii(a, b, mom, den):
    return '(-i_)*(d_(%s,%s)-(1-xi)*(%s)*%s)*%s' % (a, b, mom, den, den)

# three-gluon vertex, legs (r1,k1),(r2,k2),(r3,k3) incoming: d(r1,r2)(k1-k2)(r3)+d(r2,r3)(k2-k3)(r1)+d(r3,r1)(k3-k1)(r2)
def v3(r1, k1, r2, k2, r3, k3):
    def mv(vec, idx):  # vec: dict {K:c, L:c}
        return '(' + '+'.join('(%d)*%s(%s)' % (c, v, idx) for v, c in vec.items() if c) + ')'
    def sub(a, b):
        return {v: a.get(v, 0) - b.get(v, 0) for v in set(a) | set(b)}
    return '(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)' % (r1, r2, mv(sub(k1, k2), r3), r2, r3, mv(sub(k2, k3), r1),
                                                     r3, r1, mv(sub(k3, k1), r2))

Kv = {'K': 1}; Lv = {'L': 1}
def neg(v): return {a: -c for a, c in v.items()}
def add(a, b): return {v: a.get(v, 0) + b.get(v, 0) for v in set(a) | set(b)}

TOPO = {
 'one': dict(vx='vx(Q,-p1,-p2)*vx(p1,p2,-Q)', kv='p1', lv=None, dens={'dK': 'p1', 'dPK': 'p2'}),
 'pi':  dict(vx='vx(Q,-p1,-p2)*vx(p1,p2,-Q)', kv='Q', lv='p1', dens={'dL': 'p1', 'dKmL': 'p2'}),
 'X':   dict(vx='vx(Q,-p1,-p2)*vx(p1,-p3,-p4)*vx(p3,p2,-p5)*vx(p5,p4,-Q)', kv='p2', lv='p4',
             dens={'dPK': 'p1', 'dK': 'p2', 'dPKL': 'p3', 'dL': 'p4', 'dPL': 'p5'}),
 'R':   dict(vx='vx(Q,-p1,-p2)*vx(p1,-p3,-p4)*vx(p3,p4,-p5)*vx(p5,p2,-Q)', kv='p2', lv='p4',
             dens={'dK': 'p2', 'dPKL': 'p3', 'dL': 'p4'}, split=('dPK', 'p1', 'p5')),
 'T':   dict(vx='vx(Q,-p1,-p2)*vx(p1,-p3,-p4)*vx(p2,p4,-p5)*vx(p3,p5,-Q)', kv='p2', lv='p4',
             dens={'dPK': 'p1', 'dK': 'p2', 'dPKL': 'p3', 'dL': 'p4', 'dKL': 'p5'}),
 'G':   dict(vx='vx(Q,-p1,-p2)*vx(p2,-p3,-p4)*vx(p3,p4,-p5)*vx(p5,p1,-Q)', kv='p2', lv='p3',
             dens={'dPK': 'p1', 'dL': 'p3', 'dKmL': 'p4'}, split=('dK', 'p2', 'p5')),
}

def projections(name, loops, glu, seq, site, topo, extra='1', W=True):
    """two jobs (P1, P2).  W=True: the expression is a Ward violation W -> X = W/i (factor -i).
    For plain amplitudes (vertex/self-energy) W=False and the caller passes the needed factor in extra."""
    jobs = []
    for P, front, tok, fac in (('P1', 'mu', 'mu', '1/8'), ('P2', 'pv', 'pv', 'ipp/2')):
        g = glu.replace('SITEIDX', 'mu')
        gfac = ''
        if P == 'P2' and 'SITEIDX' in glu:
            gfac = '*pv(mu)'
        sq = [tok if (isinstance(x, str) and x == 'SITEV') else x for x in seq]
        terms = seq_terms(sq, site, tok)
        body = '+'.join('(%s)*CH(%s)' % (c, ','.join([front] + t)) for c, t in terms)
        pre = '(-i_)*' if W else ''
        jobs.append(dict(name=name + P, glu=g + gfac, body=body,
                         pref='%s(i_)^%d*(%s)*(%s)' % (pre, loops, fac, extra), topo=topo))
    return jobs

def frm(jobs, depth):
    L = ['#-', open(os.path.join(HERE, 'fw', 'hdr.txt')).read(), '#include- forcer.h',
         '#include- %s' % os.path.join(HERE, 'r1_lib.h'), '#include- %s' % os.path.join(FW, 'hattable.h'),
         'V kv,lv;', 'S Tok;']
    for j in jobs:
        L.append('L G%s = %s;' % (j['name'], j['glu']))
    L += ['.sort', '#call fulldots', '.sort']
    for j in jobs:
        L.append('L E%s = %s*G%s*(%s);' % (j['name'], j['pref'], j['name'], j['body']))
    L.append('.sort')
    L.append('Drop ' + ','.join('G%s' % j['name'] for j in jobs) + ';')
    L += ['#call chainreduce', '.sort']
    # leftovers check
    L += ['#$bad = 0;', 'if (match(CH(?a))||match(SLF(?a))||match(SLB(?a))) $bad = 1;', '.sort',
          '#if `$bad\' != 0', '#message LEFTOVER CH', '#terminate', '#endif']
    for j in jobs:
        if j['topo'] in ('pi',):
            L.append('if (expression(E%s)); id hk = 0; id hkl = 0; endif;' % j['name'])
    L.append('.sort')
    L.append('#call wickhat')
    L += ['id kk = -kv.kv; id kl = -kv.lv; id ll = -lv.lv; id kp = -kv.Q; id lp = -lv.Q; id pp = -1; id ipp = -1;']
    L += ['id %s = -%s;' % (d, d) for d in DENS]
    L += ['id Kp = kv.kv-kv.Q^2; id Lp = lv.lv-lv.Q^2; id Xp = kv.lv-kv.Q*lv.Q;', '.sort']
    for j in jobs:
        t = TOPO[j['topo']]
        st = ['if (expression(E%s));' % j['name'], '  id kv = %s;' % t['kv']]
        if t['lv']:
            st.append('  id lv = %s;' % t['lv'])
        for d, pm in t['dens'].items():
            st.append('  id %s^n1? = %s.%s^(-n1);' % (d, pm, pm))
        if 'split' in t:
            d, a, b = t['split']
            st.append('  id %s^n1? = %s.%s^-1*%s.%s^(1-n1);' % (d, a, a, b, b))
        st.append('  Multiply %s;' % t['vx'])
        st.append('endif;')
        L += st
    L += ['id Q.Q = 1;', '.sort', '#$bad = 0;',
          'if (match(kv)||match(lv)||match(kk)||match(kl)||match(ll)||match(kp)||match(lp)||match(HR(?a))||' +
          '||'.join('match(%s)' % d for d in DENS) + '||match(hk)||match(hl)||match(hkl)) $bad = 1;',
          '.sort', '#if `$bad\' != 0', '#message LEFTOVER SYM', '#terminate', '#endif',
          'PolyRatFun rat;', 'id dd = rat(4-2*ep,1);', '.sort', 'PolyRatFun;', '.sort',
          '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep;', '.sort', 'Format nospaces;', 'Format 255;']
    for j in jobs:
        L.append('#write <%s.res> "E%s=(%%E);", E%s' % ('RESFILE', j['name'], j['name']))
    L.append('.end')
    return '\n'.join(L) + '\n'

def run(setname, jobs, depth=4):
    src = frm(jobs, depth).replace('RESFILE', setname)
    path = os.path.join(FW, setname + '.frm')
    open(path, 'w').write(src)
    res = os.path.join(FW, setname + '.res')
    if os.path.exists(res):
        os.remove(res)
    p = subprocess.run([FORM, '-p', FORCER, setname + '.frm'], cwd=FW, capture_output=True, text=True)
    open(os.path.join(FW, setname + '.log'), 'w').write(p.stdout + p.stderr)
    if p.returncode != 0 or not os.path.exists(res):
        print(p.stdout[-3000:]); raise SystemExit('FORM failed for ' + setname)
    print('done', setname)

# ------------------------------------------------------------------ job sets
def jobs_oneloop():
    J = []
    seq = ['d2', S((1, -1, 0), 'dPK'), 'd1']
    glu = gpff('d1', 'd2', 'kb', 'dK')
    # one-loop Ward violation (colour C_F)
    J += projections('W1', 1, glu, seq, 1, 'one')
    # one-loop self-energy amplitude: sigma_amp = tr(pslash A)/(2p^2); return s = sigma_amp/i
    for P in ('S',):
        terms = seq_terms(seq, None, None)
        body = '+'.join('(%s)*CH(%s)' % (c, ','.join(['pv'] + t)) for c, t in terms)
        J.append(dict(name='SIG', glu=glu, body=body, pref='(-i_)*(i_)^1*(ipp/2)', topo='one'))
    # abelian-type vertex at zero gluon momentum, Lambda/i  (colour C_F - C_A/2)
    seqv = ['d2', S((1, -1, 0), 'dPK'), 'SITEV', 'PR', S((1, -1, 0), 'dPK'), 'd1']
    # build by hand: vertex token at the middle
    for P, front, tok, fac in (('P1', 'mu', 'mu', '1/8'), ('P2', 'pv', 'pv', 'ipp/2')):
        body = '(i_^5*dPK^2)*CH(%s)' % ','.join([front, 'd2', 'PR', 'SLF(1,-1,0)', tok, 'PR', 'SLF(1,-1,0)', 'd1', 'PR'])
        J.append(dict(name='VAB' + P, glu=glu, body=body, pref='(-i_)*(i_)^1*(%s)' % fac, topo='one'))
    # non-abelian vertex (colour -(i/2) C_A included here as factor), external gluon index mu, zero momentum
    vtx = v3('r1', Kv, 'r2', neg(Kv), 'mu', {})
    glun = gp('d1', 'r1', 'K', 'kb', 'dK') + '*' + vtx + '*' + '(-i_)*(d_(r2,d2)-(1-xi)*K(r2)*kb(d2)*dK)*dK'
    for P, front, fac in (('P1', 'mu', '1/8'), ('P2', 'pv', 'ipp/2')):
        body = '(i_^3*dPK)*CH(%s)' % ','.join([front, 'd2', 'PR', 'SLF(1,-1,0)', 'd1', 'PR'])
        g = glun + ('*pv(mu)' if P == 'P2' else '')
        J.append(dict(name='VNA' + P, glu=g, body=body, pref='(-i_)*(i_)^1*(%s)*(-i_/2)' % fac, topo='one'))
    # gauge loop Pi^{r1 r2}(k), k = Q, amplitude, colour C_A: gluon loop (1/2) + kap * ghost
    VX = v3('r1', Kv, 's1', neg(Lv), 't1', add(neg(Kv), Lv))
    VY = v3('r2', neg(Kv), 's2', Lv, 't2', add(Kv, neg(Lv)))
    pil = ('(1/2)*' + gpii('s1', 's2', 'L(s1)*L(s2)', 'dL') + '*' + gpii('t1', 't2', '(K(t1)-L(t1))*(K(t2)-L(t2))', 'dKmL')
           + '*' + VX + '*' + VY + '+kap*(i_)^2*L(r1)*(L(r2)-K(r2))*dL*dKmL')
    for nm, con in (('PIG', 'd_(r1,r2)'), ('PIL', 'K(r1)*K(r2)')):
        J.append(dict(name=nm, glu='(%s)*(%s)' % (pil, con), body='CH()', pref='(i_)^1/4', topo='pi'))
    # chiral fermion loop, colour T: -tr[i gbar^d1 PR S(l) i gbar^d2 PR S(l-k)]
    for nm, con in (('PFG', 'd_(d1,d2)'), ('PFL', 'kb(d1)*kb(d2)')):
        body = '(-1)*(i_^4*dL*dKmL)*CH(d1,PR,SLF(0,0,1),d2,PR,SLF(0,-1,1))'
        J.append(dict(name=nm, glu=con, body=body, pref='(i_)^1', topo='pi'))
    # one-loop graphs for the C_F^2 counterterm line (kinetic ct i(dl2+cf) kslashbar PR, B-partner i dl2, own violation)
    for P, front, tok, fac in (('P1', 'mu', 'mu', '1/8'), ('P2', 'pv', 'pv', 'ipp/2')):
        Sf = 'SLF(1,-1,0)'
        V2 = ['SLB(1,-1,0)', 'PR']
        t = []
        # site on left S
        t.append(('i_^3*dPK^2*i_*(dl2+cf)*i_*dPK', [Sf, tok, 'PR', Sf] + V2 + [Sf]))
        t.append(('(-i_^3)*dPK^2*i_*(dl2+cf)*i_*dPK', [Sf, tok, Sf] + V2 + [Sf]))
        # site on right S
        t.append(('i_*dPK*i_*(dl2+cf)*i_^3*dPK^2', [Sf] + V2 + [Sf, tok, 'PR', Sf]))
        t.append(('i_*dPK*i_*(dl2+cf)*(-i_^3)*dPK^2', [Sf] + V2 + [Sf, tok, Sf]))
        # B-partner minus derivative of the vertex: i dl2 gbar PR - i (dl2+cf) gbar PR = -i cf gbar PR
        t.append(('i_*dPK*(-i_*cf)*i_*dPK', [Sf, tok, 'PR', Sf]))
        body = '+'.join('(%s)*CH(%s)' % (c, ','.join([front, 'd2', 'PR'] + tt + ['d1', 'PR'])) for c, tt in t)
        J.append(dict(name='CL' + P, glu=glu, body=body, pref='(-i_)*(i_)^1*i_^2*(%s)' % fac, topo='one'))
    # gauge counterterm graph: C^{r1r2} = cpi*(kk d - K K) (amplitude, cpi = -K[pi_amp]) between gluon props
    gct = gp('d1', 'r1', 'K', 'kb', 'dK') + '*(kk*d_(r1,r2)-K(r1)*K(r2))*' + '(-i_)*(d_(r2,d2)-(1-xi)*K(r2)*kb(d2)*dK)*dK'
    J += projections('CG', 1, gct, seq, 1, 'one')
    return J

def jobs_twoloop(which):
    J = []
    if 'X' in which:   # crossed: v1 a(k), v2 b(l), v3 a, v4 b
        seq = ['d4', S((1, 0, -1), 'dPL'), 'd3', S((1, -1, -1), 'dPKL'), 'd2', S((1, -1, 0), 'dPK'), 'd1']
        glu = gpff('d1', 'd3', 'kb', 'dK') + '*' + gpff('d2', 'd4', 'lb', 'dL')
        for s in (1, 3, 5):
            J += projections('X%d' % s, 2, glu, seq, s, 'X')
    if 'R' in which:   # rainbow
        seq = ['d4', S((1, -1, 0), 'dPK'), 'd3', S((1, -1, -1), 'dPKL'), 'd2', S((1, -1, 0), 'dPK'), 'd1']
        glu = gpff('d1', 'd4', 'kb', 'dK') + '*' + gpff('d2', 'd3', 'lb', 'dL')
        for s in (1, 3, 5):
            J += projections('R%d' % s, 2, glu, seq, s, 'R')
    if 'T' in which:   # three-gluon; colour -(i/2) C_F C_A applied in r3
        seq = ['d3', S((1, -1, -1), 'dPKL'), 'd2', S((1, -1, 0), 'dPK'), 'd1']
        vtx = v3('r1', Kv, 'r2', Lv, 'r3', add(neg(Kv), neg(Lv)))
        glu = (gp('d1', 'r1', 'K', 'kb', 'dK') + '*' + gp('d2', 'r2', 'L', 'lb', 'dL') + '*' +
               '(-i_)*(d_(d3,r3)-(1-xi)*(kb(d3)+lb(d3))*(K(r3)+L(r3))*dKL)*dKL' + '*' + vtx)
        for s in (1, 3):
            J += projections('T%d' % s, 2, glu, seq, s, 'T')
    if 'G' in which:   # gauge loop on the gluon line; colour C_F C_A
        seq = ['d2', S((1, -1, 0), 'dPK'), 'd1']
        VX = v3('r1', Kv, 's1', neg(Lv), 't1', add(neg(Kv), Lv))
        VY = v3('r2', neg(Kv), 's2', Lv, 't2', add(Kv, neg(Lv)))
        pil = ('((1/2)*' + gpii('s1', 's2', 'L(s1)*L(s2)', 'dL') + '*' +
               gpii('t1', 't2', '(K(t1)-L(t1))*(K(t2)-L(t2))', 'dKmL') + '*' + VX + '*' + VY +
               '+kap*(i_)^2*L(r1)*(L(r2)-K(r2))*dL*dKmL)')
        glu = gp('d1', 'r1', 'K', 'kb', 'dK') + '*' + pil + '*(-i_)*(d_(r2,d2)-(1-xi)*K(r2)*kb(d2)*dK)*dK'
        J += projections('G1', 2, glu, seq, 1, 'G')
    return J

if __name__ == '__main__':
    which = sys.argv[1]
    depth = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    if which == 'one':
        run('one_d%d' % depth, jobs_oneloop(), depth)
    else:
        run('two%s_d%d' % (which, depth), jobs_twoloop(which), depth)
