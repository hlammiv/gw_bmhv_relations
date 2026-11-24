"""three-loop explicit pieces; usage: run3.py SCHEME GROUP   (GROUP in F, Db, Ds, Tb, Ts, E, Vb, Vs)"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pickle, itertools, time
import sympy as sp
from graphsF import *
sch, grps = sys.argv[1], sys.argv[2:]
cyc = [['M'] + list(p) for p in itertools.permutations(['A', 'N', 'B'])]
jobs = {
  'F':  [(T_F, (sch, s1, s2), 'F_%d%d' % (s1, s2)) for s1 in (1, -1) for s2 in (1, -1)],
  'Db': [(T_box, (sch, o, 'b'), 'Db_' + ''.join(o)) for o in cyc],
  'Ds': [(T_box, (sch, o, 's'), 'Ds_' + ''.join(o)) for o in cyc],
  'Tb': [(T_tri, (sch, s, 'b', ln), 'Tb_%d%s' % (s, ln)) for s in (1, -1) for ln in 'BC'],
  'Ts': [(T_tri, (sch, s, 's', ln), 'Ts_%d%s' % (s, ln)) for s in (1, -1) for ln in 'BC'],
  'E':  [(T_tri, (sch, s, None, 'B', True), 'E_%d' % s) for s in (1, -1)],
  'Vb': [(V_tri, (sch, s, 'b', ln), 'Vb_%d%s' % (s, ln)) for s in (1, -1) for ln in 'BC'],
  'Vs': [(V_tri, (sch, s, 's', ln), 'Vs_%d%s' % (s, ln)) for s in (1, -1) for ln in 'BC'],
}
I2 = [tuple(x) for x in itertools.product('bs', repeat=2)]
S3 = [(True, False), (False, True)]
jobs.update({
  'TA': [(T_gl, (sch, i, ()), 'TA1_' + ''.join(i)) for i in I2] + [(T_gl, (sch, (), i), 'TA2_' + ''.join(i)) for i in I2]
        + [(T_gl, (sch, (i[0],), (i[1],)), 'TA12_' + ''.join(i)) for i in I2],
  'TB': [(T_gl, (sch, a, b, s3), 'TB_%s_%s_%d' % (''.join(a), ''.join(b), n)) for t in 'bs' for a, b in (((t,), ()), ((), (t,)))
         for n, s3 in enumerate(S3)],
  'TC': [(T_gl, (sch, (), (), (True, True)), 'TC')],
  'GtA': [(Gt_g, (sch, i), 'GtA_' + ''.join(i)) for i in I2],
  'VA': [(V_exg, (sch, i), 'VAex_' + ''.join(i)) for i in I2] + [(V_3gg, (sch, i, ()), 'VA1_' + ''.join(i)) for i in I2]
        + [(V_3gg, (sch, (), i), 'VA2_' + ''.join(i)) for i in I2] + [(V_3gg, (sch, (i[0],), (i[1],)), 'VA12_' + ''.join(i)) for i in I2],
  'VB': [(V_3gg, (sch, a, b, True), 'VB_%s_%s' % (''.join(a), ''.join(b))) for t in 'bs' for a, b in (((t,), ()), ((), (t,)))],
})
for grp in grps:
    res = {}
    for f, args, tag in jobs[grp]:
        t = time.time()
        res[tag] = f(*args).run(tag + '_' + sch)
        print(tag, round(time.time() - t, 1), flush=True)
    pickle.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'res3_%s_%s.pkl' % (sch, grp)), 'wb'))
    print('done', grp, flush=True)
