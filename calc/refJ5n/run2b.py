import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pickle
from graphsF import *
fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'res2.pkl')
out = pickle.load(open(fn, 'rb'))
for s in 'BN':
    out[(s, 'bub2')] = T_bubble(s).run('bub2_' + s, order=2)
pickle.dump(out, open(fn, 'wb'))
