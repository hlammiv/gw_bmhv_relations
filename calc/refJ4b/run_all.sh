#!/bin/sh
# refJ4b: referee checks of the photon mode rule (B9).  One process at a time, nice 19, 2 GB, FORM 1 thread.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
ulimit -v 2000000
F=~/opt/form/bin/form
nice -n 19 $F -q r0_traces.frm > r0_traces.out 2>&1                     # 4D traces (FORM)
nice -n 19 python3 -I r1_rule.py   > r1_rule.out 2>&1                     # rule: c0, c1 per piece, N, mu^2p^2 terms (~20 s)
nice -n 19 python3 -I r2_hatmom.py > r2_hatmom.out 2>&1                   # hat moments (own derivation) -> hatmom_ref.h
(cat ../trackM4/form_hdr.txt; cat r3_norm.frm) > r3_norm_run.frm
nice -n 19 $F -q -p ~/opt/src/forcer r3_norm_run.frm > r3_norm.log 2>&1  # Forcer normalisation
nice -n 19 python3 -I r3_gen.py && rm -f r3_direct.res && nice -n 19 $F -q -p ~/opt/src/forcer r3_direct.frm > r3_direct.log 2>&1
rm -f r4_full.res; nice -n 19 $F -q -p ~/opt/src/forcer r4_full.frm > r4_full.log 2>&1   # full p.Pi.p, no defect identity
nice -n 19 python3 -I r7_sum.py    > r7_sum.out 2>&1                      # sums of the Forcer results
nice -n 19 python3 -I r5_power.py  > r5_power.out 2>&1                    # p^6 hard group + ct delta residues (~2 min)
nice -n 19 python3 -I r6_softsub.py > r6_softsub.out 2>&1                 # V soft at p^4, p^6
