#!/bin/bash
cd "$(dirname "$0")"
python3 -I j8_run.py pilot/p_flat_n0_z1.json 1.0 0.0 cs 8 32 SE1,SE2,CR EE P 1 1.0 flat
python3 -I j8_run.py pilot/p_n0_z1_P.json 1.0 0.0 cs 8 32
python3 -I j8_run.py pilot/p_ward_L.json 1.0 -1.5 re 8 32 SE1,SE2,CR EE,cc L 0
python3 -I j8_run.py pilot/p_ward_S.json 1.0 -1.5 re 8 32 SE1,SE2,CR EE,cc S 0
