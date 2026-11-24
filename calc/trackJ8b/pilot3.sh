#!/bin/bash
cd "$(dirname "$0")"
python3 -I j8_run.py pilot/p_n0_z10_P.json 10.0 0.0 cs 8 32
python3 -I j8_run.py pilot/p_nm02_z1_P.json 1.0 -0.2 re 8 32
python3 -I j8_run.py pilot/p_nm02raw_z1_P.json 1.0 -0.2 re 8 32 SE1,SE2,CR EE,cc P 1 1.0 bulkB 10
python3 -I j8_run.py pilot/p_n0_z0.1_P.json 0.1 0.0 cs 8 32
python3 -I j8_run.py pilot/p_ward08_L.json 1.0 -0.8 re 8 32 SE1,SE2,CR EE,cc L 0
python3 -I j8_run.py pilot/p_ward08_S.json 1.0 -0.8 re 8 32 SE1,SE2,CR EE,cc S 0
