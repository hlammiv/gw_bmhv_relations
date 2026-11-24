import sys, os, pickle
HERE = '/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7'; sys.path.insert(0, HERE)
import gen, sympy as sp
res = {}
base = [('V', 'mv2', 'i_'), ('S', gen.add(gen.QQ, gen.K1, -1)), ('V', 'mv1', 'i_')]
for nm, ph, loops in (('ym', 'YM', 2), ('ymct', 'YMCT', 1)):
    g = (nm, 'C2CA', base, [(ph, 'mv1', 'mv2', gen.K1)], loops)
    r, mons = gen.compute_expr(gen.integrand(g, '', '0', 0), gen.PROJ['SE'], loops, 'c2ca_' + nm); res[nm] = r; print(nm, len(mons), flush=True)
r, mons = gen.compute_expr(gen.se_3g(), gen.PROJ['SE'], 2, 'c2ca_3g'); res['3g'] = r; print('3g', len(mons), max(sum(m) for m in mons))
pickle.dump(res, open(HERE + '/res_c2ca.pkl', 'wb'))
