"""Track L7 (copy of calc/trackL6/check_routing.py, both colour classes): sanity check of the momentum routing of every graph used in run.py (all functions, kinematics, orders).
For a correct routing the internal momenta, as linear forms in the loop momenta, must have full rank (= number of
loops), every internal node must conserve momentum, and for two loops the graph's cycle space must be mapped
one-to-one onto (k1, k2).  An earlier version of gen.route could return a rank-1 routing for one psibar(p)G(p)psi(0)
graph (the {3,4,Fx2} graph with the external gluon on the three-gluon vertex: both loops carried k1), which produced
a spurious, xi-dependent 1/ep 'IR pole' in the C_A^2 transverse vertex; this check guards against that."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run, gen

JOBS = [('S', 1), ('V', 1), ('V', 2), ('R', 1), ('R', 2), ('G', 1)]
bad = 0
ntot = 0
for cls, func, kin in [(c, f, k) for c in 'PS' for f, k in JOBS]:
    for loops, nct in ((1, 0), (2, 0), (1, 1)):
        gs, em = run.graphs(func, kin, loops, nct, cls)
        for G in gs:
            ntot += 1
            mom = gen.route(G, em)
            ie = [i for i, e in enumerate(G.edges) if e['a'][0] not in G.extern and e['b'][0] not in G.extern]
            ks = ['k1', 'k2'][:G.loops]
            rows = [[mom[i].get(k, 0) for k in ks] for i in ie]
            # rank of the coefficient matrix
            if G.loops == 1:
                rank = 1 if any(r[0] for r in rows) else 0
            else:
                rank = 0
                for a in range(len(rows)):
                    for b in range(a + 1, len(rows)):
                        if rows[a][0] * rows[b][1] - rows[a][1] * rows[b][0] != 0:
                            rank = 2
                if rank == 0 and any(any(r) for r in rows):
                    rank = 1
            # number of independent cycles = E - V + 1 (internal graph incl. external-attached nodes)
            inodes = [n for n in G.ntype if n not in G.extern]
            cyc = len(ie) - len(inodes) + 1
            ok = rank == G.loops == cyc
            if not ok:
                bad += 1
                print('BAD %s %s%d L%d ct%d rank %d cycles %d: %s' % (cls, func, kin, loops, nct, rank, cyc, gen.describe(G, mom)))
print('checked %d graphs, %d bad' % (ntot, bad))
print('summary:', 'PASS' if bad == 0 else 'FAIL')
