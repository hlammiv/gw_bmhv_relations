"""Runs dressed.compute() (the expensive part) and pickles the value dicts."""
import os, sys, time, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import dressed
t0 = time.time()
res = dressed.compute(verbose=True, nproc=8)
pickle.dump({k: {kk: str(vv.as_expr()) for kk, vv in v.items()} for k, v in res.items()},
            open(os.path.join(HERE, "dressed_vals.pkl"), "wb"))
print("done %.0fs" % (time.time() - t0))
