#!/bin/sh
# Track L3: foreground, about 1 min in total, < 200 MB.  python with python-flint and sympy (user site-packages are
# added inside the scripts, so `python -I` works).  Uses the two-loop engine of calc/trackL2 (engine.py, common2.py,
# algebra.py) and reads calc/trackL2/twoloop.out.
cd "$(dirname "$0")"
for f in ghostsector gluon fvertex zconv; do
  echo "== $f"; python -I $f.py > $f.out 2>&1; tail -8 $f.out
done
