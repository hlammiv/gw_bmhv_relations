#!/bin/sh
# Track L2: foreground, about 40 s in total, < 150 MB.  python3 with python-flint and sympy.
cd "$(dirname "$0")"
for f in oneloop twoloop rg; do
  echo "== $f"; python3 $f.py > $f.out 2>&1; tail -12 $f.out
done
