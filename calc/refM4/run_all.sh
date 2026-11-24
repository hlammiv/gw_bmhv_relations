#!/bin/bash
# refM4: independent recomputation of the Kreimer-scheme Y^2 TrY^5 vertex (referee).  ~4 min total.
set -e; cd "$(dirname "$0")"; ulimit -v 2000000; export OMP_NUM_THREADS=1
F="nice -n 19 $HOME/opt/form/bin/form -p $HOME/opt/src/forcer"
python3 gen.py tri; python3 gen.py bl
cp outer.frm qedv.frm fw/; (cd fw && nice -n 19 $HOME/opt/form/bin/form outer.frm > outer.log && $F qedv.frm > qedv.log)
for f in fw/tri_*.frm fw/bl_*.frm; do (cd fw && $F $(basename $f) > $(basename ${f%.frm}).log); done
nice -n 19 python3 assemble.py tri > tri_assemble.out
nice -n 19 python3 assemble.py bl  > bl_variants.out
