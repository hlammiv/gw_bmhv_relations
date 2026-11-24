#!/bin/bash
cd "$(dirname "$0")"
python3 -I j8_run.py pilot/p_nm06_z1_P.json 1.0 -0.6 re 8 32
python3 -I j8_run.py pilot/p_nm06raw4_z1_P.json 1.0 -0.6 re 8 32 SE1,SE2,CR EE,cc P 1 1.0 bulkB 4
python3 -I j8_run.py pilot/p_nm04_z1_P.json 1.0 -0.4 re 8 32
python3 -I j8_run.py pilot/p_nm01_z1_P.json 1.0 -0.1 re 8 32
python3 -I j8_run.py pilot/p_n0_z1_w2_P.json 1.0 0.0 cs 8 32 SE1,SE2,CR EE,cc P 1 2.0
python3 -I j8_run.py pilot/p_n0_z1_r10_P.json 1.0 0.0 cs 10 40
