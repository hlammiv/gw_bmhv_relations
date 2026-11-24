#!/bin/sh
# Referee checks for Track K (about 2 min; rk1 dominates).  Nothing from papers/ is executed; rk3 reads one ancillary file as text.
cd "$(dirname "$0")"
python3 rk1_bilinears.py > rk1_output.txt && echo rk1 ok
python3 rk2_fourquark.py > rk2_output.txt && echo rk2 ok
python3 -I rk3_naterop_spot.py > rk3_output.txt && echo rk3 ok
python3 rk4_penguin.py > rk4_output.txt && echo rk4 ok
python3 rk5_flavour_test.py > rk5_output.txt && echo rk5 ok
