#!/bin/bash
# J13b: literature relations (seconds) and the two-loop closed-loop penguin (about 4 min, < 200 MB, FORM 1 thread).
# Wrap in the shared flock when run on the shared machine.
set -e
cd "$(dirname "$0")"
python3 -I lit_relation.py > lit_relation.log 2>&1      # writes lit_relation.out
nice -n 19 bash -c 'ulimit -v 2000000; OMP_NUM_THREADS=1 python3 -I penguin2l.py' > penguin2l.log 2>&1   # writes penguin2l.out
