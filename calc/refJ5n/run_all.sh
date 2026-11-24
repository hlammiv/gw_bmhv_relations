#!/bin/bash
# Referee J5n pipeline (own code; nothing imported from calc/trackJ5n).  Wrap in the shared lock when run locally.
set -e; cd "$(dirname "$0")"
python3 -I rg_tables.py ../trackJ5n/analysis.out > rg_tables.out   # tier 1: own RG + conversion fit on the worker's tables
python3 -I rgformula.py > rgformula.out                          # own derivation of the b2B-b2N formula
(cd fw && python3 -I ../hm.py 5)                                 # own hat-moment table (degree <= 5)
python3 -I run2.py B N; python3 -I run2b.py                      # one/two-loop pieces
export FORMHDR=$PWD/form_hdr_ws.txt                              # small header with WorkSpace 40M (10M overflows in BMHV)
python3 -I run3.py N GtA TC E Ds Ts Vs VB TB F Db Tb Vb VA TA
python3 -I run3.py B GtA TC E Ds Ts Vs VB TB F Db Tb Vb VA TA
python3 -I compare_classes.py > compare_classes.out
python3 -I assemble.py > /dev/null                               # -> assemble.out, R_own.pkl
python3 -I rg_own.py > rg_own.out
python3 -I assemble_K0.py > /dev/null; python3 -I rg_own_K0.py > rg_own_K0.out   # K[C_AS2] -> 0 sensitivity test
