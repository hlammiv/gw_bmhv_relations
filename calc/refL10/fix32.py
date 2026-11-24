"""recompute term 32 (S2 GGG counterterm graph) after the component-sum fix, update per_A2.pkl"""
import sys, os, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, run, graphs, integ
HERE = os.path.dirname(os.path.abspath(__file__))
PER = pickle.load(open(os.path.join(HERE, 'per_A2.pkl'), 'rb'))
ts = graphs.twoloop_A()
t = ts[32]
E = run.run_form(t['form'], 'A2_32', t['s'])
c = run.colf(t['col'], lambda N: N / 2) * sp.nsimplify(t['sym'])
nl, v = run.integrate_term(t, E)
PER = [x for x in PER if x[1] != 32] + [('A2', 32, nl, sp.expand(c * v))]
pickle.dump(PER, open(os.path.join(HERE, 'per_A2.pkl'), 'wb'))
print('done')
