#!/bin/sh
# Referee, Track M. wolframscript + python3. About 7 minutes (rm4 takes 6), one kernel, memory below 0.5 GB.
cd "$(dirname "$0")"
for s in rm0_intcheck rm1_validation rm2_bmhv rm3_oneloop_two_momenta rm4_ndr; do
  wolframscript -file $s.wl > $s.out 2>&1; cat $s.out
done
python3 -I rm5_charges.py > rm5_charges.out; cat rm5_charges.out
