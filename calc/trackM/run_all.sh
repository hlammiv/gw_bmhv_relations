#!/bin/sh
# Track M. Requires wolframscript. Total run time about 6 minutes, one kernel, memory well below 1 GB.
cd "$(dirname "$0")"
for s in m1_validation m2_bmhv_triangle m3_ndr_reading m4_bose_sum; do
  wolframscript -file $s.wl > $s.out 2>&1
  cat $s.out
done
