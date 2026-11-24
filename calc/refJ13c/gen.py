# Referee J13c: independent two-loop QCD non-singlet vertex of Larin's operator
# psibar gamma^[jn1 jn2 jn3] psi (zero momentum insertion), vector current and quark
# self-energy, n_f = 0, general covariant gauge xi (Larin: propagator (g - xi kk/k^2)/k^2).
# Own Feynman rules (Peskin conventions, Minkowski), own topologies, own projectors.
# Writes FORM/Forcer files into fw/; prefactors (powers of i, colour, symmetry) applied in assemble.py.
import itertools, os
HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')

def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i+1, len(p)):
            if p[i] > p[j]: s = -s
    return s

def antisym(idx):
    """(1/n!) sum sign * g_(1,perm) as FORM string"""
    terms = []
    for p in itertools.permutations(range(len(idx))):
        s = perm_sign(p)
        terms.append(('+' if s > 0 else '-') + 'g_(1,' + ','.join(idx[i] for i in p) + ')')
    return '(' + ''.join(terms) + ')/%d' % len(terms)

def slash(mom):  # mom: list of (coef, vector)
    return '(' + ''.join('%+d*g_(1,%s)' % (c, v) for c, v in mom) + ')'

def dot(mom, idx):
    return '(' + ''.join('%+d*%s(%s)' % (c, v, idx) for c, v in mom) + ')'

def gprop(i, j, mom, line):
    # numerator of gluon propagator g_ij - xi k_i k_j / k^2 ; denominators added separately
    return '(d_(%s,%s)-xi*%s*%s*%s^-1)' % (i, j, dot(mom, i), dot(mom, j), line + '.' + line)

def v3(jm1, k1, m2, k2, m3, k3):
    # 3-gluon vertex kinematic part (all incoming): g^{jm1m2}(k1-k2)^m3 + g^{m2m3}(k2-k3)^jm1 + g^{m3m1}(k3-k1)^m2
    def diff(a, b):
        return [(c, v) for c, v in a] + [(-c, v) for c, v in b]
    return '(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)' % (
        jm1, m2, dot(diff(k1, k2), m3), m2, m3, dot(diff(k2, k3), jm1), m3, jm1, dot(diff(k3, k1), m2))

OPS = {  # operator string, list of projections (name, projector string placed first in trace)
    'SE': (None, [('S', 'g_(1,Q)*Q.Q^-1')]),
    'V':  ('g_(1,jm1)', [('V1', 'g_(1,jm1)'), ('V2', 'Q(jm1)*g_(1,Q)*Q.Q^-1')]),
    'A':  ('g_(1,jn1,jn2,jn3)', [('A1', antisym(['jn3', 'jn2', 'jn1'])),
           ('A2', '(Q(jn3)*%s+Q(jn1)*%s+Q(jn2)*%s)*g_(1,Q)*Q.Q^-1' % (
               antisym(['jn2', 'jn1']), antisym(['jn3', 'jn2']), antisym(['jn1', 'jn3'])))]),
}

# Topologies. Quark line elements listed in MATRIX order (outgoing end first):
# ('v', lorentz index) quark-gluon vertex gamma^idx ; ('q', momentum, line) quark propagator.
# 'glue' = extra non-chain factor string ; 'den' = gluon/ghost denominators ; vx = Forcer vertices.
Q = [(1, 'Q')]
def sub(*a):
    r = [(1, 'Q')]
    for v in a: r.append((-1, v))
    return r

TOPS = {
 # one loop: v1 emits gluon k=p2, quark p1 = Q-p2
 'L1': dict(chain=[('v', 'ja1'), ('q', sub('p2'), 'p1'), ('v', 'jb1')],
            glue=gprop('ja1', 'jb1', [(1, 'p2')], 'p2'), den=['p2'],
            vx='vx(Q,-p1,-p2)*vx(p1,p2,-Q)'),
 # rainbow: gluon A = p4 (k1) v1-v4, gluon B = p5 (k2) v2-v3; quark p1=Q-k1, p2=Q-k1-k2, p3=Q-k1
 'R': dict(chain=[('v', 'ja1'), ('q', sub('p4'), 'p3'), ('v', 'jb1'), ('q', sub('p4', 'p5'), 'p2'),
                  ('v', 'jb2'), ('q', sub('p4'), 'p1'), ('v', 'ja2')],
           glue=gprop('ja1', 'ja2', [(1, 'p4')], 'p4') + '*' + gprop('jb1', 'jb2', [(1, 'p5')], 'p5'),
           den=['p4', 'p5'], vx='vx(Q,-p1,-p4)*vx(p1,-p2,-p5)*vx(p2,p5,-p3)*vx(p3,p4,-Q)'),
 # crossed: A = p4 (k1) v1-v3, B = p5 (k2) v2-v4; p1=Q-k1, p2=Q-k1-k2, p3=Q-k2
 'X': dict(chain=[('v', 'jb2'), ('q', sub('p5'), 'p3'), ('v', 'ja2'), ('q', sub('p4', 'p5'), 'p2'),
                  ('v', 'jb1'), ('q', sub('p4'), 'p1'), ('v', 'ja1')],
           glue=gprop('ja1', 'ja2', [(1, 'p4')], 'p4') + '*' + gprop('jb1', 'jb2', [(1, 'p5')], 'p5'),
           den=['p4', 'p5'], vx='vx(Q,-p1,-p4)*vx(p1,-p2,-p5)*vx(p2,p4,-p3)*vx(p3,p5,-Q)'),
 # 3-gluon: v1 gluon a k1=p3 (index ja1 at quark, jc1 at X), v2 gluon b k2=p4 (jb1, jc2),
 # v3 gluon c k1+k2 = p5 (je1 at quark, jc3 at X); quark p1=Q-k1, p2=Q-k1-k2. X incoming k1,k2,-(k1+k2)
 'T': dict(chain=[('v', 'je1'), ('q', sub('p3', 'p4'), 'p2'), ('v', 'jb1'), ('q', sub('p3'), 'p1'), ('v', 'ja1')],
           glue=gprop('ja1', 'jc1', [(1, 'p3')], 'p3') + '*' + gprop('jb1', 'jc2', [(1, 'p4')], 'p4') + '*'
                + gprop('je1', 'jc3', [(1, 'p3'), (1, 'p4')], 'p5') + '*'
                + v3('jc1', [(1, 'p3')], 'jc2', [(1, 'p4')], 'jc3', [(-1, 'p3'), (-1, 'p4')]),
           den=['p3', 'p4', 'p5'], vx='vx(Q,-p1,-p3)*vx(p1,-p2,-p4)*vx(p3,p4,-p5)*vx(p2,p5,-Q)'),
 # gluon-loop self-energy insertion: k = p2 (= p5), loop l = p3, k-l = p4; quark p1 = Q-k
 # D(k)_{ja1 jc1} V3(k,jc1; -l,jr1; -(k-l),js1) D(l)_{jr1 jr2} D(k-l)_{js1 js2} V3(-k,jc2; l,jr2; k-l,js2) D(k)_{jc2 jb1}
 'G': dict(chain=[('v', 'jb1'), ('q', sub('p2'), 'p1'), ('v', 'ja1')],
           glue=gprop('ja1', 'jc1', [(1, 'p2')], 'p2') + '*' + gprop('jc2', 'jb1', [(1, 'p2')], 'p5') + '*'
                + v3('jc1', [(1, 'p2')], 'jr1', [(-1, 'p3')], 'js1', [(-1, 'p2'), (1, 'p3')]) + '*'
                + gprop('jr1', 'jr2', [(1, 'p3')], 'p3') + '*' + gprop('js1', 'js2', [(1, 'p2'), (-1, 'p3')], 'p4') + '*'
                + v3('jc2', [(-1, 'p2')], 'jr2', [(1, 'p3')], 'js2', [(1, 'p2'), (-1, 'p3')]),
           den=['p2', 'p3', 'p4', 'p5'], vx='vx(Q,-p1,-p2)*vx(p2,-p3,-p4)*vx(p3,p4,-p5)*vx(p1,p5,-Q)'),
 # ghost-loop insertion: ghost momenta l = p3 (X1 -> X2), l-k (X2 -> X1) on line p4 = k-l reversed
 # vertex factors p_out^mu: X1 gluon jc1 : l^jc1 ; X2 gluon jc2 : (l-k)^jc2
 'H': dict(chain=[('v', 'jb1'), ('q', sub('p2'), 'p1'), ('v', 'ja1')],
           glue=gprop('ja1', 'jc1', [(1, 'p2')], 'p2') + '*' + gprop('jc2', 'jb1', [(1, 'p2')], 'p5') + '*'
                + dot([(1, 'p3')], 'jc1') + '*' + dot([(1, 'p3'), (-1, 'p2')], 'jc2'),
           den=['p2', 'p3', 'p4', 'p5'], vx='vx(Q,-p1,-p2)*vx(p2,-p3,-p4)*vx(p3,p4,-p5)*vx(p1,p5,-Q)'),
}

def build(top, op):
    T = TOPS[top]; opstr, projs = OPS[op]
    qpos = [i for i, e in enumerate(T['chain']) if e[0] == 'q']
    exprs = []
    ins_list = [None] if opstr is None else qpos
    for ins in ins_list:
        parts = []; dens = list(T['den'])
        for i, e in enumerate(T['chain']):
            if e[0] == 'v':
                parts.append('g_(1,%s)' % e[1])
            else:
                parts.append(slash(e[1])); dens.append(e[2])
                if i == ins:
                    parts.append(opstr); parts.append(slash(e[1])); dens.append(e[2])
        denstr = '*'.join('%s.%s^-1' % (d, d) for d in dens)
        for pname, pstr in projs:
            name = '%sY%sY%s' % (top, pname, 'i%d' % ins if ins is not None else 'x')
            exprs.append((name, '%s*%s*%s*%s*%s' % (pstr, '*'.join(parts), T['glue'], denstr, T['vx'])))
    return exprs

HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()

def write_form(top, op):
    ex = build(top, op)
    fn = os.path.join(FW, '%s_%s.frm' % (top, op))
    out = os.path.join(FW, '%s_%s.res' % (top, op))
    s = HDR + '\nS D;\nDimension D;\n#include- forcer.h\nS xi;\nI ja1,ja2,jb1,jb2,jc1,jc2,jc3,je1,jr1,jr2,js1,js2,jm1,jn1,jn2,jn3;\n'
    for name, e in ex:
        s += 'L %s = %s;\n' % (name, e)
    s += 'tracen,1;\n.sort\nid Q.Q^-1 = 1;\nid Q.Q = 1;\nid D = 4-2*ep;\n.sort\n#call Forcer(msbarexpand=4,keepzeta2)\n.sort\nFormat nospaces;\nFormat 255;\n'
    s += '#write <%s> "* begin"\n' % out
    for name, _ in ex:
        s += '#write <%s> "%s = %%E;", %s\n' % (out, name, name)
    s += '.end\n'
    open(fn, 'w').write(s)
    return fn, out

# Gram matrices and gluon self-energy (one loop) as a separate file
def write_aux():
    fn = os.path.join(FW, 'aux.frm'); out = os.path.join(FW, 'aux.res')
    S1 = antisym(['jn1', 'jn2', 'jn3']); S2 = antisym(['jn1', 'jn2', 'jn3', 'jn4']) + '*Q(jn4)*g_(1,Q)*Q.Q^-1'
    P1 = OPS['A'][1][0][1]; P2 = OPS['A'][1][1][1]
    ex = [('GA11', P1 + '*' + S1), ('GA12', P1 + '*' + S2), ('GA21', P2 + '*' + S1), ('GA22', P2 + '*' + S2),
          ('GV11', 'g_(1,jm1)*g_(1,jm1)'), ('GV12', 'g_(1,jm1)*Q(jm1)*g_(1,Q)*Q.Q^-1'),
          ('GV21', 'Q(jm1)*g_(1,Q)*Q.Q^-1*g_(1,jm1)'), ('GV22', 'Q(jm1)*g_(1,Q)*Q.Q^-1*Q(jm1)*g_(1,Q)*Q.Q^-1'),
          # tree-level projections of plain operators (should equal Gram rows with t1=1, t2=0)
          ('TA1', P1 + '*g_(1,jn1,jn2,jn3)'), ('TA2', P2 + '*g_(1,jn1,jn2,jn3)')]
    s = HDR + '\nS D;\nDimension D;\n#include- forcer.h\nS xi;\nI ja1,ja2,jb1,jb2,jc1,jc2,jc3,je1,jr1,jr2,js1,js2,jm1,jn1,jn2,jn3,jn4;\n'
    for n, e in ex:
        s += 'L %s = %s;\n' % (n, e)
    # one-loop gluon self-energy, external momentum Q, loop l=p1, Q-l=p2, open indices jm1 (in), jn1 (out)
    gl = v3('jm1', [(1, 'Q')], 'jr1', [(-1, 'p1')], 'js1', [(-1, 'Q'), (1, 'p1')]) + '*' + gprop('jr1', 'jr2', [(1, 'p1')], 'p1') + \
        '*' + gprop('js1', 'js2', [(1, 'Q'), (-1, 'p1')], 'p2') + '*' + v3('jn1', [(-1, 'Q')], 'jr2', [(1, 'p1')], 'js2', [(1, 'Q'), (-1, 'p1')]) + \
        '*p1.p1^-1*p2.p2^-1*vx(Q,-p1,-p2)*vx(p1,p2,-Q)'
    gh = 'p1(jm1)*(p1(jn1)-Q(jn1))*p1.p1^-1*p2.p2^-1*vx(Q,-p1,-p2)*vx(p1,p2,-Q)'
    s += 'L PgT = d_(jm1,jn1)*%s;\nL PgL = Q(jm1)*Q(jn1)*Q.Q^-1*%s;\nL PhT = d_(jm1,jn1)*%s;\nL PhL = Q(jm1)*Q(jn1)*Q.Q^-1*%s;\n' % (gl, gl, gh, gh)
    gs = s.split('L PgT')[0] + 'tracen,1;\n.sort\nid Q.Q^-1 = 1;\nid Q.Q = 1;\n.sort\nFormat nospaces;\nFormat 255;\n'
    for n, _ in ex:
        s = s.replace('L %s = ' % n, '* ')
    gout = os.path.join(FW, 'gram.res')
    gs += '#write <%s> "* begin"\n' % gout
    for n, _ in ex:
        gs += '#write <%s> "%s = %%E;", %s\n' % (gout, n, n)
    gs += '.end\n'
    open(os.path.join(FW, 'gram.frm'), 'w').write(gs)
    names = ['PgT', 'PgL', 'PhT', 'PhL']
    s += 'tracen,1;\n.sort\nid Q.Q^-1 = 1;\nid Q.Q = 1;\nid D = 4-2*ep;\n.sort\n#call Forcer(msbarexpand=4,keepzeta2)\n.sort\nFormat nospaces;\nFormat 255;\n'
    s += '#write <%s> "* begin"\n' % out
    for n in names:
        s += '#write <%s> "%s = %%E;", %s\n' % (out, n, n)
    s += '.end\n'
    open(fn, 'w').write(s)
    return fn, out

if __name__ == '__main__':
    os.makedirs(FW, exist_ok=True)
    jobs = [write_aux()]
    for top in TOPS:
        for op in ('SE', 'V', 'A'):
            jobs.append(write_form(top, op))
    with open(os.path.join(HERE, 'jobs.txt'), 'w') as f:
        for fn, out in jobs: f.write(os.path.basename(fn) + '\n')
    print(len(jobs), 'files')
