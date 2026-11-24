#!/bin/bash
cd "$(dirname "$0")"
python3 -I j8_run.py pilot/p_n0_z1_P.json 1.0 0.0 cs 8 32
python3 -I j8_run.py pilot/p_n0_z3_P.json 3.0 0.0 cs 8 32
