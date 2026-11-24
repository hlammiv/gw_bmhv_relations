#!/bin/bash
# Track F6na: run all scripts (one thread, low priority, memory-capped). Each script exits non-zero on failure.
cd "$(dirname "$0")"
for s in q0_derive q0b_stable q0c_gram q1_factors q2_box q3_profile q4_bardeen; do
  OMP_NUM_THREADS=1 bash -c "ulimit -v 2000000; nice -n 19 python3 $s.py" > $s.out 2>&1
  echo "$s exit $?"
done
