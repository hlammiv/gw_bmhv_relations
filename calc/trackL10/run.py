"""Track L10 (GG5) driver: builds FORM/Forcer programs for the runs below, runs them (locally or as a lenore job)
and parses the results.

  python3 -I run.py make RUN [chunk-size]   -> writes fw/RUN_<n>.frm and fw/RUN.manifest
  python3 -I run.py form RUN [n ...]        -> runs FORM on the chunks (skips finished ones)
  python3 -I run.py parse RUN               -> res_RUN.pkl  {(projection, class, graph#): sympy expression}

Runs (projection strings use mu1, mu2, mu3 for legs E1 (p), E2 (-p), E3 (0 in K1)):
  bb   K0 barred block (validation against E21/L8): PB(12)p3, PB(13)p2, PB(23)p1, p1p2p3
  bh   K0 M_bh block: GH(12)p3, GH(13)p2, GH(23)p1
  hb   K1 (p+te, -p-te, 0), e hat, O(t): PB(12)e3, p1p2e3, PB(13)e2, p1p3e2, PB(23)e1, p2p3e1
  hh   K1 M_hh block (validation against L9/refL9): GH(12)e3, GH(13)e2, GH(23)e1
  hb2  K2 (p, -p-te, te), e hat, O(t): as hb
  bh2  K2, e barred and orthogonal to p, O(t): GH(12)e3, GH(13)e2, GH(23)e1
  one-loop checks are included in bb, bh (class l1).
"""
import os, sys, pickle, re, subprocess, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORMBIN = os.environ.get('FORMBIN', os.path.expanduser('~/opt/form/bin/form'))
FORCER = os.environ.get('FORMPATH', os.path.expanduser('~/opt/src/forcer'))
HDRF = os.environ.get('FORMHDR', os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt'))

RUNS = {
    'bb': ('K0', None, {'A': ('PB(mu1,mu2)*p(mu3)', []), 'B1': ('PB(mu1,mu3)*p(mu2)', []),
                        'B2': ('PB(mu2,mu3)*p(mu1)', []), 'V': ('p(mu1)*p(mu2)*p(mu3)', [])}),
    'bh': ('K0', None, {'A': ('GH(mu1,mu2)*p(mu3)', ['E1', 'E2']), 'B1': ('GH(mu1,mu3)*p(mu2)', ['E1', 'E3']),
                        'B2': ('GH(mu2,mu3)*p(mu1)', ['E2', 'E3'])}),
    'hb': ('K1', 'h', {'A': ('PB(mu1,mu2)*e(mu3)', ['E3']), 'Av': ('p(mu1)*p(mu2)*e(mu3)', ['E3']),
                       'B1': ('PB(mu1,mu3)*e(mu2)', ['E2']), 'B1v': ('p(mu1)*p(mu3)*e(mu2)', ['E2']),
                       'B2': ('PB(mu2,mu3)*e(mu1)', ['E1']), 'B2v': ('p(mu2)*p(mu3)*e(mu1)', ['E1'])}),
    'hh': ('K1', 'h', {'A': ('GH(mu1,mu2)*e(mu3)', ['E1', 'E2', 'E3']), 'B1': ('GH(mu1,mu3)*e(mu2)', ['E1', 'E2', 'E3']),
                       'B2': ('GH(mu2,mu3)*e(mu1)', ['E1', 'E2', 'E3'])}),
    'bh2': ('K2', 'b', {'A': ('GH(mu1,mu2)*e(mu3)', ['E1', 'E2']), 'B1': ('GH(mu1,mu3)*e(mu2)', ['E1', 'E3']),
                        'B2': ('GH(mu2,mu3)*e(mu1)', ['E2', 'E3'])}),
}
RUNS['hb2'] = ('K2', 'h', RUNS['hb'][2])
CLASSES = {'bb': ('l1', 'l2', 'ct'), 'bh': ('l1', 'l2', 'ct')}


def form_rules(et, deriv):
    """FORM statements after the definition of the expressions"""
    L = []
    vecs = ['k1', 'k2']
    R = ['repeat;']
    for a, b, c in (('ii1', 'ii2', 'ii3'),):
        for F_, tr in (('PB', 'dd-mh'), ('GH', 'mh')):
            R += ['id %s(ii1?,ii2?)*%s(ii2?,ii3?) = %s(ii1,ii3);' % (F_, F_, F_),
                  'id %s(ii2?,ii1?)*%s(ii2?,ii3?) = %s(ii1,ii3);' % (F_, F_, F_),
                  'id %s(ii1?,ii2?)*%s(ii3?,ii2?) = %s(ii1,ii3);' % (F_, F_, F_),
                  'id %s(ii2?,ii1?)*%s(ii3?,ii2?) = %s(ii1,ii3);' % (F_, F_, F_),
                  'id %s(ii1?,ii1?) = %s;' % (F_, tr)]
        R += ['id PB(ii1?,ii2?)*GH(ii2?,ii3?) = 0;', 'id PB(ii2?,ii1?)*GH(ii2?,ii3?) = 0;',
              'id PB(ii1?,ii2?)*GH(ii3?,ii2?) = 0;', 'id PB(ii2?,ii1?)*GH(ii3?,ii2?) = 0;']
    for k in vecs:
        R += ['id PB(%s,ii1?) = %s(ii1)-%sh(ii1);' % (k, k, k), 'id PB(ii1?,%s) = %s(ii1)-%sh(ii1);' % (k, k, k),
              'id PB(%s,vv?) = %s.vv-%sh.vv;' % (k, k, k), 'id PB(vv?,%s) = %s.vv-%sh.vv;' % (k, k, k),
              'id PB(%sh,?aa) = 0;' % k, 'id PB(?aa,%sh) = 0;' % k,
              'id GH(%s,ii1?) = %sh(ii1);' % (k, k), 'id GH(ii1?,%s) = %sh(ii1);' % (k, k),
              'id GH(%s,vv?) = %sh.vv;' % (k, k), 'id GH(vv?,%s) = %sh.vv;' % (k, k),
              'id GH(%sh,ii1?) = %sh(ii1);' % (k, k), 'id GH(ii1?,%sh) = %sh(ii1);' % (k, k),
              'id GH(%sh,vv?) = %sh.vv;' % (k, k), 'id GH(vv?,%sh) = %sh.vv;' % (k, k)]
    R += ['id PB(p,ii1?) = p(ii1);', 'id PB(ii1?,p) = p(ii1);', 'id PB(p,vv?) = p.vv;', 'id PB(vv?,p) = p.vv;',
          'id GH(p,?aa) = 0;', 'id GH(?aa,p) = 0;']
    if et == 'h':
        R += ['id PB(e,?aa) = 0;', 'id PB(?aa,e) = 0;', 'id GH(e,ii1?) = e(ii1);', 'id GH(ii1?,e) = e(ii1);',
              'id GH(e,vv?) = e.vv;', 'id GH(vv?,e) = e.vv;']
    elif et == 'b':
        R += ['id GH(e,?aa) = 0;', 'id GH(?aa,e) = 0;', 'id PB(e,ii1?) = e(ii1);', 'id PB(ii1?,e) = e(ii1);',
              'id PB(e,vv?) = e.vv;', 'id PB(vv?,e) = e.vv;']
    R += ['id k1.k1h = k1h.k1h;', 'id k2.k1h = k1h.k2h;', 'id k1.k2h = k1h.k2h;', 'id k2.k2h = k2h.k2h;',
          'id p.k1h = 0;', 'id p.k2h = 0;', 'id e.p = 0;', 'id p.p = -1;']
    if et == 'h':
        R += ['id e.k1 = e.k1h;', 'id e.k2 = e.k2h;']
    elif et == 'b':
        R += ['id e.k1h = 0;', 'id e.k2h = 0;']
    R.append('endrepeat;')
    rules = '\n'.join(R)
    pre = ('if (count(t,1) != 1) discard;\nid t = 1;' if deriv else 'id t = 0;') + '\n.sort'
    L.append('#$bad = 0;\nif (count(PB,1,GH,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER PB/GH\n#terminate\n#endif')
    # pair averaging of e
    if et == 'h':
        L.append('id e.e = hh;\nid e.k1h^2 = hh*k1h.k1h/mh;\nid e.k1h*e.k2h = hh*k1h.k2h/mh;\nid e.k2h^2 = hh*k2h.k2h/mh;')
    elif et == 'b':
        L.append('id e.e = hq;\nid e.k1^2 = hq*inb1*(k1.k1-k1h.k1h+k1.p^2);\n'
                 'id e.k1*e.k2 = hq*inb1*(k1.k2-k1h.k2h+k1.p*k2.p);\nid e.k2^2 = hq*inb1*(k2.k2-k2h.k2h+k2.p^2);')
    L.append('.sort')
    L.append('#$bad = 0;\nif (count(e,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER e\n#terminate\n#endif')
    # hat moments
    L.append('Multiply HMf(0,0,0);\nrepeat;\nid k1h.k1h*HMf(n1?,n2?,n3?) = HMf(n1+1,n2,n3);\n'
             'id k1h.k2h*HMf(n1?,n2?,n3?) = HMf(n1,n2+1,n3);\nid k2h.k2h*HMf(n1?,n2?,n3?) = HMf(n1,n2,n3+1);\nendrepeat;')
    L.append('.sort\n#include- hm.h\n.sort')
    L.append('#$bad = 0;\nif (count(HMf,1,k1h,1,k2h,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER HM\n#terminate\n#endif')
    L.append('id g11 = k1.k1+k1.p^2;\nid g12 = k1.k2+k1.p*k2.p;\nid g22 = k2.k2+k2.p^2;\nid dd = 4-2*ep;\n.sort')
    return pre, rules, '\n'.join(L)


def forcer_tail(nloops):
    L = []
    if nloops == 2:
        L.append('id k1.k1 = -p1.p1; id k1.k2 = -p1.p3; id k2.k2 = -p3.p3; id k1.p = -p1.Q; id k2.p = -p3.Q;')
        L.append('id D1^n1? = (-1)^n1*p1.p1^-n1; id D2^n1? = (-1)^n1*p2.p2^-n1; id D3^n1? = (-1)^n1*p3.p3^-n1;\n'
                 'id D4^n1? = (-1)^n1*p4.p4^-n1; id D5^n1? = (-1)^n1*p5.p5^-n1;')
        L.append('Multiply vx(Q,-p1,-p2)*vx(p1,-p3,-p5)*vx(p2,p5,-p4)*vx(p3,p4,-Q);')
    else:
        L.append('id k1.k1 = -p1.p1; id k1.p = -p1.Q;')
        L.append('id D1^n1? = (-1)^n1*p1.p1^-n1; id D2^n1? = (-1)^n1*p2.p2^-n1;')
        L.append('Multiply vx(Q,-p1,-p2)*vx(p1,p2,-Q);')
    L.append('.sort')
    L.append('#$bad = 0;\nif (count(k1,1,k2,1,p,1,D1,1,D2,1,D3,1,D4,1,D5,1,g11,1,g12,1,g22,1,dd,1)) $bad = 1;\n.sort\n'
             '#if `$bad\' != 0\n#message LEFTOVER mom\n#terminate\n#endif')
    L.append('#call Forcer(msbarexpand=4,keepzeta2)\nB ep;\n.sort\nFormat nospaces;\nFormat 250;')
    return '\n'.join(L)


def program(exprs, et, deriv, nloops, outfile):
    """exprs: list of (name, built dict) -- one expression per file (the stepwise Multiply acts on all)"""
    assert len(exprs) == 1
    name, B = exprs[0]
    hdr = open(HDRF).read().rstrip()
    alltxt = B['head'] + ''.join(B['ferm']) + ''.join(B['fac'])
    nidx = max([int(x) for x in re.findall(r'\bjx(\d+)\b', alltxt)] + [1])
    pre, rules, post = form_rules(et, deriv)
    P = [hdr, '#include- forcer.h',
         'S dd,xi,epi,cT,ce,c3,c4,cCA,cC2,mh,hh,hq,inb1,t(:1),D1,D2,D3,D4,D5,g11,g12,g22,n1,n2,n3;',
         'V k1,k2,p,e,k1h,k2h,vv;', 'CF PB,GH,HMf;',
         'I mu1=dd,mu2=dd,mu3=dd,ii1,ii2,ii3,%s;' % ','.join('jx%d=dd' % i for i in range(1, nidx + 1)),
         '#procedure pbrules\n' + rules + '\n#endprocedure',
         'L %s = %s%s;' % (name, B['head'], ''.join('*' + f for f in B['ferm'])),
         '.sort']
    if B['ferm']:
        P += ['tracen,1;', '.sort', '#call pbrules', '.sort']
    for f in B['fac']:
        P += ['Multiply %s;' % f, '.sort', '#call pbrules', '.sort']
    P += [pre, post, forcer_tail(nloops)]
    P.append('#write <%s> "%s=%%E;", %s' % (outfile, name, name))
    P.append('.end')
    return '\n'.join(P) + '\n'


def make(run, chunk=4, only=None):
    kin, et, projs = RUNS[run.split('-')[0]]
    deriv = kin in ('K1', 'K2')
    gs = gen.all_graphs()
    classes = CLASSES.get(run, ('l2', 'ct'))
    if os.environ.get('L10_CLASSES'):
        classes = tuple(os.environ['L10_CLASSES'].split(','))
    items = []
    for cl in classes:
        for gi, G in enumerate(gs[cl]):
            for pn, (pstr, hat) in projs.items():
                proj = {'E1': pstr, 'E2': '1', 'E3': '1'}
                s = gen.build(G, kin, et, proj, hat)
                if s is None:
                    continue
                items.append(((pn, cl, gi), s, G.loops))
    os.makedirs(FW, exist_ok=True)
    man = []
    n = 0
    for nl in (1, 2):
        sel = [it for it in items if it[2] == nl]
        for i in range(0, len(sel), chunk):
            grp = sel[i:i + chunk]
            tag = '%s_%d' % (run, n)
            exprs = [('X%d' % j, s) for j, (key, s, _) in enumerate(grp)]
            assert len(exprs) == 1
            open(os.path.join(FW, tag + '.frm'), 'w').write(program(exprs, et, deriv, nl, tag + '.res'))
            man.append((tag, [key for key, _, _ in grp]))
            n += 1
    pickle.dump(man, open(os.path.join(FW, run + '.manifest'), 'wb'))
    print(run, 'expressions', len(items), 'chunks', n)
    return man


def run_form(tag):
    res = os.path.join(FW, tag + '.res')
    ok = res + '.ok'
    if os.path.exists(ok):
        return
    if os.path.exists(res):
        os.remove(res)
    t0 = time.time()
    r = subprocess.run([FORMBIN, '-q', '-p', FORCER + ':' + HERE, tag + '.frm'], cwd=FW, capture_output=True,
                       text=True, env=dict(os.environ, OMP_NUM_THREADS='1'))
    open(os.path.join(FW, tag + '.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode != 0 or not os.path.exists(res):
        raise RuntimeError('FORM failed %s: %s' % (tag, (r.stdout + r.stderr)[-1500:]))
    open(ok, 'w').write('%.1f\n' % (time.time() - t0))
    print(tag, 'done %.1f s' % (time.time() - t0), flush=True)


def parse(run):
    import sympy as sp
    man = pickle.load(open(os.path.join(FW, run + '.manifest'), 'rb'))
    loc = {s: sp.Symbol(s) for s in ('ep', 'xi', 'cT', 'ce', 'c3', 'c4', 'cCA', 'cC2', 'mh', 'hh', 'hq', 'inb1', 'z2', 'z3',
                                     'z4', 'z5', 'epi')}
    out = {}
    missing = []
    for tag, keys in man:
        if not os.path.exists(os.path.join(FW, tag + '.res.ok')):
            missing.append(tag)
            continue
        txt = open(os.path.join(FW, tag + '.res')).read().replace('\n', '').replace(' ', '')
        vals = {}
        for st in txt.split(';'):
            if st:
                nm, ex = st.split('=', 1)
                vals[nm] = sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=loc)
        for j, key in enumerate(keys):
            out[key] = vals['X%d' % j]
    pickle.dump(out, open(os.path.join(HERE, 'res_%s.pkl' % run), 'wb'))
    print(run, 'parsed', len(out), 'missing chunks', len(missing))
    return out


if __name__ == '__main__':
    cmd, run = sys.argv[1], sys.argv[2]
    if cmd == 'make':
        make(run, int(sys.argv[3]) if len(sys.argv) > 3 else 4)
    elif cmd == 'form':
        man = pickle.load(open(os.path.join(FW, run + '.manifest'), 'rb'))
        sel = sys.argv[3:]
        for tag, _ in man:
            one = 'vx(p1,p2,-Q);' in open(os.path.join(FW, tag + '.frm')).read()
            if sel == ['L1'] and not one:
                continue
            if sel == ['L2'] and one:
                continue
            if sel and sel[0] not in ('L1', 'L2') and tag.split('_')[-1] not in sel:
                continue
            run_form(tag)
    elif cmd == 'parse':
        parse(run)
