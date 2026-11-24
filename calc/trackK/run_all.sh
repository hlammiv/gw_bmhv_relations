#!/bin/sh
# Track K: run every check (about 30 s, < 1 GB).  Outputs are stored next to the scripts.
cd "$(dirname "$0")"
python3 k1_validate.py   > k1_output.txt && echo k1 ok
python3 k2_bilinears.py  > k2_output.txt && echo k2 ok
python3 k3_fourfermi.py  > k3_output.txt && echo k3 ok
python3 k4_literature.py > k4_output.txt && echo k4 ok
python3 k5_penguin.py    > k5_output.txt && echo k5 ok
