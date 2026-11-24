"""two-loop explicit pieces (both schemes) + bubble to O(ep)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pickle, itertools, time
import sympy as sp
from graphsF import *
out = {}
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'res2.pkl')
if os.path.exists(fn): out = pickle.load(open(fn, 'rb'))
cyc = [['M'] + list(p) for p in itertools.permutations(['A', 'N', 'B'])]
for sch in sys.argv[1:] or 'BN':
    t = time.time()
    if (sch, 'bub1') not in out:
        out[(sch, 'bub1')] = T_bubble(sch).run('bub1_' + sch, order=1)
        out[(sch, 'kin')] = sum(T_bubble(sch, j).run('kin%d_%s' % (j, sch), order=0) for j in (0, 1))
    if (sch, 'box2') not in out:
        out[(sch, 'box2')] = sp.expand(sum(T_box(sch, o).run('box2_%s_%s' % (''.join(o), sch)) for o in cyc))
    if (sch, 'tri2') not in out:
        out[(sch, 'tri2')] = sp.expand(sum(T_tri(sch, s).run('tri2_%d_%s' % (s, sch)) for s in (1, -1)))
    if (sch, 'vtri2') not in out:
        out[(sch, 'vtri2')] = sp.expand(sum(V_tri(sch, s).run('vtri2_%d_%s' % (s, sch)) for s in (1, -1)))
    if (sch, 'A2') not in out:
        out[(sch, 'T1gl')] = T_gl(sch).run('T1gl_' + sch)
        out[(sch, 'T1bub')] = T_bubble(sch).run('T1bub_' + sch)
        out[(sch, 'TA2')] = sp.expand(sum(T_gl(sch, (t,), ()).run('TA2a%s_%s' % (t, sch)) + T_gl(sch, (), (t,)).run('TA2b%s_%s' % (t, sch)) for t in 'bs'))
        out[(sch, 'TB2')] = sp.expand(T_gl(sch, s3=(True, False)).run('TB2a_' + sch) + T_gl(sch, s3=(False, True)).run('TB2b_' + sch))
        out[(sch, 'Gt1')] = Gt_g(sch).run('Gt1_' + sch)
        out[(sch, 'GtA2')] = sp.expand(sum(Gt_g(sch, (t,)).run('GtA2%s_%s' % (t, sch)) for t in 'bs'))
        out[(sch, 'V1')] = sp.expand(V_exg(sch).run('V1ex_' + sch) + V_3gg(sch).run('V13g_' + sch))
        out[(sch, 'VA2')] = sp.expand(sum(V_exg(sch, (t,)).run('VA2ex%s_%s' % (t, sch)) + V_3gg(sch, (t,), ()).run('VA2a%s_%s' % (t, sch))
                                       + V_3gg(sch, (), (t,)).run('VA2b%s_%s' % (t, sch)) for t in 'bs'))
        out[(sch, 'VB2')] = V_3gg(sch, s3=True).run('VB2_' + sch)
        out[(sch, 'A2')] = 1
    pickle.dump(out, open(fn, 'wb'))
    print(sch, 'done', time.time() - t, flush=True)
