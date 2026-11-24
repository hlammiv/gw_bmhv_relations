# refL7 driver.  usage: python3 -I run.py one|se|v1|v2|gh|rc   (results -> res_<step>.pkl)
import sys, os, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import sympy as sp
import gen

step = sys.argv[1]
cTs = {'SW': '0', 'BM': '5/6'}   # transverse finite S2 photon/gluon ct: abelian SW 2312.11291 (none) / BM 2004.14398 (5/6)
res = {}
def run(name, expr, proj, loops):
    r, mons = gen.compute_expr(expr, proj, loops, '%s_%s' % (step, name))
    res[name] = r
    print(name, 'monomials', len(mons), 'maxdeg', max(sum(m) for m in mons), flush=True)

if step == 'one':
    g = gen.se_oneloop()[0]
    run('SE', gen.integrand(g, '', '0', 0), gen.PROJ['SE'], 1)
    for kin in (1, 2):
        for gg in gen.vertex_oneloop(kin):
            for P in ('V1', 'V2'):
                run('V%d_%s' % (kin, P), gen.integrand(gg, '', '0', 0), gen.PROJ[P], 1)
    run('VP_g', gen.vp_oneloop('g'), '1', 1)
    run('VP_QQ', gen.vp_oneloop('QQ'), '1', 1)
    run('GH', gen.ghost_graph('one', '0'), '1', 1)
    for kin in ('cp', 'psip'):
        run('RC_' + kin, gen.rcpsi_graph(kin, 'one', '0'), 'gi_(1)/4', 1)
elif step == 'se':
    for cn, cT in cTs.items():
        for g in gen.se_graphs(cT, 0):
            if cn == 'BM' and g[1] != 'C2S2': continue
            run('%s_%s' % (cn, g[0]), gen.integrand(g, '', cT, 0), gen.PROJ['SE'], g[4])
elif step in ('v1', 'v2'):
    kin = int(step[1])
    for cn, cT in cTs.items():
        for g in gen.vertex_graphs(kin, cT, 0):
            if cn == 'BM' and g[1] != 'C2S2': continue
            for P in ('V1', 'V2'):
                run('%s_%s_%s' % (cn, g[0], P), gen.integrand(g, '', cT, 0), gen.PROJ[P], g[4])
elif step == 'gh':
    for cn, cT in cTs.items():
        run('%s_vp' % cn, gen.ghost_graph('vp', cT), '1', 2)
        run('%s_ct' % cn, gen.ghost_graph('ct', cT), '1', 1)
elif step == 'rc':
    for cn, cT in cTs.items():
        for kin in ('cp', 'psip'):
            run('%s_%s_vp' % (cn, kin), gen.rcpsi_graph(kin, 'vp', cT), 'gi_(1)/4', 2)
            run('%s_%s_ct' % (cn, kin), gen.rcpsi_graph(kin, 'ct', cT), 'gi_(1)/4', 1)
pickle.dump(res, open(os.path.join(HERE, 'res_%s.pkl' % step), 'wb'))
print('done', step)
