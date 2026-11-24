#!/usr/bin/env python3
"""Track J4d, d2: DIRECT evaluation with an integrand generator that shares nothing with gr_lib.build.

FORM engine: d2_lib.h (BMHV chain algebra copied from the referee engine calc/refJ4c/r1_lib.h).  The Ward violation
is built from its definition, W = V(p,p) - dA/dp (photon insertion and derivative insertion on every fermion
propagator of the open line; the hat identity is not used), X = W/i.  Projections P1 = tr(gbar_mu X^mu)/8 = x + y/4,
P2 = tr(pslash p_mu X^mu)/(2 p^2) = x + y (normalisation of refJ4c, calibrated there and in 'cal' here).
Dressed photon: -i P (Pi_R P)^n /(k^2)^(1+n), Pi_R = closed form of calc/trackM3 (exact in eps) with
I0 = G(1,1)(-k^2)^{-eps} = ex(k)/ep (Forcer).  Lagrangian counterterms (Papers I/II, calc/trackM3/fermion2.out).
Hat moments: table from d1_direct.hat_class (isotropic pairings).  Forcer at p_E^2 = 1; the log is restored from the
homogeneity of each piece (loops + ex insertions).
Usage: python3 -I d2_form.py <part> [depth]   part in {cal, Y4T2, Y2T22}
"""
import os, sys, json, time, subprocess, re
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read().strip()
if os.environ.get('J4D_WS'):
    HDR = HDR.replace('#: WorkSpace 10M', '#: WorkSpace %s' % os.environ['J4D_WS'])
T0 = time.time()
def say(*a): print(*a, flush=True)
ep, eps, xi, Lg = sp.symbols('ep epsilon xi L')
z2, z3, z4, z5 = sp.symbols('z2 z3 z4 z5')
DENS = ['dK', 'dL', 'dPK', 'dPKL', 'dPL']

# ------------------------------------------------------------------ hat table
def hattable(maxdeg):
    fn = os.path.join(FW, 'd2_hattable%d.h' % maxdeg)
    if os.path.exists(fn): return fn
    import d1_direct as D1
    out = ['* d2 hat table: HR(a,b,c) <-> (kh^2)^a (lh^2)^b (kh.lh)^c (Euclidean), Kp,Lp,Xp perp invariants',
           'CTable,sparse,HR(3);']
    for a in range(maxdeg + 1):
        for b in range(maxdeg + 1 - a):
            for c in range(maxdeg + 1 - a - b):
                terms = D1.hat_moment(a, b, c)
                s = []
                for (co, a2, b2, c2) in terms:
                    co = sp.factor(co.subs(D1.eps, ep))
                    n, dn = sp.fraction(sp.together(co))
                    s.append('rat(%s,%s)*Kp^%d*Lp^%d*Xp^%d' % (str(sp.expand(n)).replace('**', '^'),
                                                              str(sp.expand(dn)).replace('**', '^'), a2, b2, c2))
                out.append('Fill HR(%d,%d,%d) = %s;' % (a, b, c, '+'.join(s) or '0'))
    open(fn, 'w').write('\n'.join(out) + '\n')
    return fn

# ------------------------------------------------------------------ dressed photon strings
def dressed(n, which):
    """returns {e: (A, B)} FORM strings: photon factor (-i)[A d_(a,b) + B v(a) v(b)] split by the power e of EX."""
    kk, hk, dK, EX, iep, iD1, dd = sp.symbols('kk hk dK EXK iep iD1 dd') if which == 'K' else \
        sp.symbols('ll hl dL EXL iep iD1 dd')
    kb2, kh2 = kk - hk, hk
    I0 = EX*iep
    P1 = -I0*(2 - dd)*iD1 - sp.Rational(2, 3)*iep
    P2 = -I0*iD1*(dd/2*kb2 + kh2) + (2*kb2 + kh2)/3*iep + kb2/3
    def tm(A, B):
        a1, b1 = A; a2, b2 = B
        return (sp.expand(a1*a2), sp.expand(a1*b2 + b1*a2 + b1*b2*kb2))
    Pp = (sp.Integer(1), -(1 - xi)*dK)
    T = Pp
    for _ in range(n):
        T = tm(T, (P2, P1)); T = tm(T, Pp)
    a, b = [sp.expand(x*dK**(1 + n)) for x in T]
    out = {}
    for e in range(n + 1):
        A = sp.expand(a).coeff(EX, e); B = sp.expand(b).coeff(EX, e)
        f = lambda x: str(sp.expand(x)).replace('**', '^')
        out[e] = (f(A), f(B))
    return out

def photon(a, b, which, n):
    """{e: FORM string} for the photon between bar indices a, b; n = 0 tree."""
    v, dn = ('kb', 'dK') if which == 'K' else ('lb', 'dL')
    if n == 0:
        return {0: '(-i_)*(d_(%s,%s)-(1-xi)*%s(%s)*%s(%s)*%s)*%s' % (a, b, v, a, v, b, dn, dn)}
    return {e: '(-i_)*((%s)*d_(%s,%s)+(%s)*%s(%s)*%s(%s))' % (A, a, b, B, v, a, v, b) for e, (A, B) in dressed(n, which).items()}

# ------------------------------------------------------------------ fermion chains
def S(c, den): return ('S', c, den)

def seq_terms(seq, site, tok):
    terms = [('1', [])]
    for i, it in enumerate(seq):
        new = []
        if isinstance(it, str):
            for c, t in terms: new.append(('(%s)*i_' % c, t + [it, 'PR']))
        elif it[0] == 'S':
            c3 = 'SLF(%d,%d,%d)' % it[1]; den = it[2]
            if i == site:
                for c, t in terms:
                    new.append(('(%s)*i_^3*%s^2' % (c, den), t + [c3, tok, 'PR', c3]))      # photon insertion
                    new.append(('(%s)*(-i_^3)*%s^2' % (c, den), t + [c3, tok, c3]))         # -d/dp of S
            else:
                for c, t in terms: new.append(('(%s)*i_*%s' % (c, den), t + [c3]))
        elif it[0] == 'KIN':          # kinetic counterterm i c kslash_bar P_R
            for c, t in terms: new.append(('(%s)*i_*(%s)' % (c, it[1]), t + ['SLB(%d,%d,%d)' % it[2], 'PR']))
        elif it[0] == 'OWN':          # own violation of a counterterm: -i c gbar^mu P_R
            for c, t in terms: new.append(('(%s)*(-i_)*(%s)' % (c, it[1]), t + [tok, 'PR']))
        terms = new
    return terms

TOPO = {
 'one': dict(vx='vx(Q,-p1,-p2)*vx(p1,p2,-Q)', kv='p1', lv=None, dens={'dK': 'p1', 'dPK': 'p2'}, exK='p1'),
 'X': dict(vx='vx(Q,-p1,-p2)*vx(p1,-p3,-p4)*vx(p3,p2,-p5)*vx(p5,p4,-Q)', kv='p2', lv='p4',
           dens={'dPK': 'p1', 'dK': 'p2', 'dPKL': 'p3', 'dL': 'p4', 'dPL': 'p5'}, exK='p2', exL='p4'),
 'R': dict(vx='vx(Q,-p1,-p2)*vx(p1,-p3,-p4)*vx(p3,p4,-p5)*vx(p5,p2,-Q)', kv='p2', lv='p4',
           dens={'dK': 'p2', 'dPKL': 'p3', 'dL': 'p4'}, split=('dPK', 'p1', 'p5'), exK='p2', exL='p4'),
}

def jobs_for(name, loops, glu_by_e, seq, site, topo, extra='1'):
    """jobs (P1, P2) x (ex power e); each job: dict(name, glu, body, pref, topo, nl)."""
    J = []
    for e, glu in glu_by_e.items():
        for P, front, tok, fac in (('P1', 'mu', 'mu', '1/8'), ('P2', 'pv', 'pv', 'ipp/2')):
            terms = seq_terms(seq, site, tok)
            body = '+'.join('(%s)*CH(%s)' % (c, ','.join([front] + t)) for c, t in terms)
            J.append(dict(name='%s%se%d' % (name, P, e), glu=glu, body=body,
                          pref='(-i_)*(i_)^%d*(%s)*(%s)' % (loops, fac, extra), topo=topo, nl=loops + e))
    return J

def frm(jobs, depth, hat):
    L = ['#-', HDR, '#include- forcer.h', '#include- %s' % os.path.join(HERE, 'd2_lib.h'), '#include- %s' % hat,
         'V kv,lv;']
    for j in jobs: L.append('L G%s = %s;' % (j['name'], j['glu']))
    L += ['.sort', '#call fulldots', '.sort']
    for j in jobs: L.append('L E%s = %s*G%s*(%s);' % (j['name'], j['pref'], j['name'], j['body']))
    L.append('.sort')
    L.append('Drop ' + ','.join('G%s' % j['name'] for j in jobs) + ';')
    L += ['#call chainreduce', '.sort']
    L += ['#$bad = 0;', 'if (match(CH(?a))||match(SLF(?a))||match(SLB(?a))) $bad = 1;', '.sort',
          '#if `$bad\' != 0', '#message LEFTOVER CH', '#terminate', '#endif']
    L.append('#call wickhat')
    L += ['id kk = -kv.kv; id kl = -kv.lv; id ll = -lv.lv; id kp = -kv.Q; id lp = -lv.Q; id pp = -1; id ipp = -1;']
    L += ['id %s = -%s;' % (d, d) for d in DENS]
    L += ['id Kp = kv.kv-kv.Q^2; id Lp = lv.lv-lv.Q^2; id Xp = kv.lv-kv.Q*lv.Q;', '.sort']
    for j in jobs:
        t = TOPO[j['topo']]
        st = ['if (expression(E%s));' % j['name'], '  id kv = %s;' % t['kv']]
        if t['lv']: st.append('  id lv = %s;' % t['lv'])
        for d, pm in t['dens'].items(): st.append('  id %s^n1? = %s.%s^(-n1);' % (d, pm, pm))
        if 'split' in t:
            d, a, b = t['split']
            st.append('  id %s^n1? = %s.%s^-1*%s.%s^(1-n1);' % (d, a, a, b, b))
        st.append('  id EXK^2 = ex(%s,%s);' % (t['exK'], t['exK']))
        st.append('  id EXK = ex(%s);' % t['exK'])
        if 'exL' in t: st.append('  id EXL = ex(%s);' % t['exL'])
        st.append('  Multiply %s;' % t['vx'])
        st.append('endif;')
        L += st
    L += ['id Q.Q = 1;', '.sort', '#$bad = 0;',
          'if (match(kv)||match(lv)||match(kk)||match(kl)||match(ll)||match(kp)||match(lp)||match(HR(?a))||' +
          '||'.join('match(%s)' % d for d in DENS) + '||match(hk)||match(hl)||match(hkl)||match(EXK)||match(EXL)) $bad = 1;',
          '.sort', '#if `$bad\' != 0', '#message LEFTOVER SYM', '#terminate', '#endif',
          'PolyRatFun rat;', 'id dd = rat(4-2*ep,1);', 'id iep^n1? = rat(1,ep^n1);', 'id iD1^n1? = rat(1,(3-2*ep)^n1);',
          '.sort', 'PolyRatFun;', '.sort',
          '#call Forcer(msbarexpand=%d,keepzeta2)' % depth, 'B ep;', '.sort', 'Format nospaces;', 'Format 255;']
    for j in jobs: L.append('#write <RESFILE> "E%s=(%%E);", E%s' % (j['name'], j['name']))
    L.append('.end')
    return '\n'.join(L) + '\n'

def run(setname, jobs, depth, hat):
    res = os.path.join(FW, setname + '.res')
    if not os.path.exists(res):
        src = frm(jobs, depth, hat).replace('RESFILE', setname + '.res')
        path = os.path.join(FW, setname + '.frm')
        open(path, 'w').write(src)
        p = subprocess.run([FORM, '-p', FORCER, setname + '.frm'], cwd=FW, capture_output=True, text=True)
        open(os.path.join(FW, setname + '.log'), 'w').write(p.stdout[-20000:] + p.stderr)
        if p.returncode != 0 or not os.path.exists(res):
            print(p.stdout[-3000:]); raise SystemExit('FORM failed for ' + setname)
        say('   FORM %s done (%.0fs)' % (setname, time.time() - T0))
    txt = open(res).read()
    out = {}
    for name, body in re.findall(r'E(\w+)=\((.*?)\);', txt, re.S):
        b = body.replace('\n', '').replace(' ', '').replace('i_', 'I').replace('^', '**')
        out[name] = sp.sympify(b, locals=dict(ep=eps, xi=xi, z2=z2, z3=z3, z4=z4, z5=z5, I=sp.I))
    return out

# ------------------------------------------------------------------ groups
SEQ = {
 'R': ['d4', S((1, -1, 0), 'dPK'), 'd3', S((1, -1, -1), 'dPKL'), 'd2', S((1, -1, 0), 'dPK'), 'd1'],
 'X': ['d4', S((1, 0, -1), 'dPL'), 'd3', S((1, -1, -1), 'dPKL'), 'd2', S((1, -1, 0), 'dPK'), 'd1'],
}
PH = {'R': (('d1', 'd4'), ('d2', 'd3')), 'X': (('d1', 'd3'), ('d2', 'd4'))}
SITES = {'R': {1: 's3', 3: 's2', 5: 's1'}, 'X': {1: 's3', 3: 's2', 5: 's1'}}   # by line momentum: PK = s1
ONE = ['d2', S((1, -1, 0), 'dPK'), 'd1']
d1s = '(-xi*iep)'
ckin2 = '(-(93*xi^2-16*xi-157)/720*iep)'
cvert2 = '(-(24*xi^2-3*xi-1)/180*iep)'
cfin2 = '((471*xi^2-92*xi+1221)/43200)'
cf1 = '((5+xi)/6)'
x2tot = '((153+4*xi+3*xi^2)/720*iep+%s)' % cfin2

def prod_glu(g1, g2):
    out = {}
    for e1, s1 in g1.items():
        for e2, s2 in g2.items():
            out[e1 + e2] = '%s*%s' % (s1, s2) if e1 + e2 not in out else out[e1 + e2] + '+%s*%s' % (s1, s2)
    return out

def groups(part):
    G = {}
    if part == 'cal':
        G['one'] = jobs_for('one', 1, photon('d1', 'd2', 'K', 0), ONE, 1, 'one')
        G['Y2T2'] = jobs_for('Ytt', 1, photon('d1', 'd2', 'K', 1), ONE, 1, 'one')
        return G
    if part == 'Y2T22':
        G['Y2T22'] = jobs_for('Ytww', 1, photon('d1', 'd2', 'K', 2), ONE, 1, 'one')
        return G
    for g in ('R', 'X'):
        (ka, kb_), (la, lb_) = PH[g]
        for dn in ('k', 'l'):
            gk = photon(ka, kb_, 'K', 1 if dn == 'k' else 0)
            gl = photon(la, lb_, 'L', 1 if dn == 'l' else 0)
            glu = {}
            for e1, s1 in gk.items():
                for e2, s2 in gl.items():
                    glu.setdefault(e1 + e2, []).append('%s*%s' % (s1, s2))
            glu = {e: '(' + '+'.join(v) + ')' for e, v in glu.items()}
            for site, sl in SITES[g].items():
                lab = '%s_%s_%s' % (g, dn, sl)
                nm = '%s%s%s' % (g, dn, sl)
                J = jobs_for(nm + 'g', 2, glu, SEQ[g], site, g)
                pD, pT = photon('d1', 'd2', 'K', 1), photon('d1', 'd2', 'K', 0)
                kinL = ['d2', S((1, -1, 0), 'dPK'), None, S((1, -1, 0), 'dPK'), 'd1']
                if g == 'R' and sl in ('s1', 's3'):
                    c, ph = (d1s, pD) if dn == 'k' else (ckin2, pT)
                    seq = list(kinL); seq[2] = ('KIN', c, (1, -1, 0))
                    J += jobs_for(nm + 'f', 1, ph, seq, 1 if sl == 's3' else 3, 'one')
                if g == 'X' and ((dn == 'k' and sl == 's1') or (dn == 'l' and sl == 's3')):
                    J += jobs_for(nm + 'f', 1, pD, ONE, 1, 'one', extra=d1s)
                if g == 'X' and ((dn == 'k' and sl == 's3') or (dn == 'l' and sl == 's1')):
                    J += jobs_for(nm + 'f', 1, pT, ONE, 1, 'one', extra=cvert2)
                G[lab] = J
    pD, pT = photon('d1', 'd2', 'K', 1), photon('d1', 'd2', 'K', 0)
    for c, nm, ph in ((cf1, 'O1f', pD), (cfin2, 'O2f', pT)):
        for pos, sl in ((1, 's3'), (3, 's1')):
            seq = ['d2', S((1, -1, 0), 'dPK'), ('KIN', c, (1, -1, 0)), S((1, -1, 0), 'dPK'), 'd1']
            G['%s_%s' % (nm, sl)] = jobs_for('%s%s' % (nm, sl), 1, ph, seq, pos, 'one')
    G['T1'] = jobs_for('Tone', 1, pD, ['d2', S((1, -1, 0), 'dPK'), ('OWN', cf1), S((1, -1, 0), 'dPK'), 'd1'], None, 'one')
    G['T2'] = jobs_for('Ttwo', 1, pT, ['d2', S((1, -1, 0), 'dPK'), ('OWN', x2tot), S((1, -1, 0), 'dPK'), 'd1'], None, 'one')
    return G

def withlog(e, n):
    ex = sum((-n*eps*Lg)**k/sp.factorial(k) for k in range(6))
    s = sp.expand(sp.expand(e)*ex)
    return sp.expand(sum(s.coeff(eps, k)*eps**k for k in range(-6, 1)))

if __name__ == '__main__':
    part = sys.argv[1]
    depth = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    hat = hattable(6)
    G = groups(part)
    out = {}
    tot = [0, 0]
    for lab, J in G.items():
        vals = run('d2_%s_%s_d%d' % (part, lab, depth), J, depth, hat)
        P = {'P1': 0, 'P2': 0}
        for j in J:
            pj = 'P1' if 'P1e' in j['name'] else 'P2'
            P[pj] += withlog(vals[j['name']], j['nl'])
        x = sp.expand((4*P['P1'] - P['P2'])/3); y = sp.expand(4*(P['P2'] - P['P1'])/3)
        x = x.subs(z4, sp.Rational(2, 5)*z2**2); y = y.subs(z4, sp.Rational(2, 5)*z2**2)
        out[lab] = (x, y); tot[0] += x; tot[1] += y
        say('  %-10s x = %s ; y = %s' % (lab, sp.collect(sp.expand(x), [eps, Lg], sp.factor), sp.collect(sp.expand(y), [eps, Lg], sp.factor)))
    say('  TOTAL      x = %s ; y = %s' % (sp.collect(sp.expand(tot[0]), [eps, Lg], sp.factor), sp.collect(sp.expand(tot[1]), [eps, Lg], sp.factor)))
    json.dump({lab: [str(x), str(y)] for lab, (x, y) in out.items()}, open(os.path.join(FW, 'd2_%s_groups_d%d.json' % (part, depth)), 'w'))
    say('done in %.0fs' % (time.time() - T0))
