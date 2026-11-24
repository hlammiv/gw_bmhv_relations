#!/bin/sh
# Track M7. python3 (numpy) + FORM 4.3.1 + wolframscript (Track M engine calc/trackM/m_engine.wl).
# gen7.py ~5 min (colour einsums, FORM), eval7.wl ~4 min; one process, < 1 GB.
cd "$(dirname "$0")"
python3 -I check_vertices.py > check_vertices.out 2>&1
python3 -I gen7.py > gen7.out 2>&1
wolframscript -file eval7.wl > eval7.out 2>&1
cat check_vertices.out eval7.out
