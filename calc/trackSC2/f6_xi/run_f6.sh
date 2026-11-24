#!/bin/bash
# SC2/F6: two-loop region pieces, gauge part (G) and, as regression, Feynman part (F), with the copied refM5 engine.
cd "$(dirname "$0")"
for P in G F; do
  export SC2_PART=$P
  python3 -I two_loop_xi.py T > run_T_$P.log 2>&1
  python3 -I two_loop_xi.py D > run_D_$P.log 2>&1; echo EXIT $? >> run_D_$P.log
  python3 -I assemble_xi.py D > assemble_$P.out 2>&1
done
