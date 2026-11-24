#!/bin/bash
cd "$(dirname "$0")"
python3 -I j8_run.py pilot/p_ward12_L.json 1.0 -1.2 re 8 48 SE1,SE2,CR EE,cc L 0 1.0 bulkB 0 1e-16
python3 -I j8_run.py pilot/p_ward12_S.json 1.0 -1.2 re 8 48 SE1,SE2,CR EE,cc S 0 1.0 bulkB 0 1e-16
python3 -I j8_run.py pilot/p_ward12_L_r10.json 1.0 -1.2 re 10 56 SE1,SE2,CR EE,cc L 0 1.0 bulkB 0 1e-16
