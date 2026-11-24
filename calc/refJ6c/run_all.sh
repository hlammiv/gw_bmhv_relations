#!/bin/bash
# Referee J6c. FORM < 1 s each (run without the 2 GB ulimit: FORM reserves more virtual memory); python under the lock.
cd "$(dirname "$0")/fw"
~/opt/form/bin/form -q ../r1_loops.frm > ../r1_loops.out
~/opt/form/bin/form -q ../r3_delta.frm > ../r3_delta.out
cd ..
python3 -I -u r2_check.py > r2_check.out
python3 -I -u r4_delta.py > r4_delta.out
