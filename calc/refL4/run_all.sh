#!/bin/sh
# refL4: independent referee check of Track L4 (calc/trackL4, trackL_colour_K.tex).
# Engine eng/ = copy of calc/refL3/eng (= calc/refL2b engine); builder, routing, colour, diagrams new (build.py,
# diagrams.py).  Nothing imported from calc/trackL2, trackL3, trackL4.  Total about 5 min, < 150 MB, python3 + sympy + numpy.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
python3 test1.py > test1.out                                 # one-loop smoke tests
python3 run_vertex.py N > vertex_N.out                        # two-loop SE + vertex, NDR
python3 run_vertex.py B > vertex_B.out                        # BMHV, BM one-loop counterterms (YM d-dim, as BM)
python3 run_vertex.py B ymbar > vertex_B_ymbar.out            # BMHV with 4-dim YM singular CTs (convention test)
cp vertex_N.pkl vertex_N_ymbar.pkl
python3 analysis_vertex.py > analysis_vertex.out
python3 analysis_vertex.py ymbar > analysis_vertex_ymbar.out
python3 run_rc.py > rc.out                                    # Rbar c psi, kinematics c(0) and psi(0)
python3 analysis_rc.py > analysis_rc.out
python3 invariants.py > invariants.out                        # which K/B combination is convention independent
grep -h "FAILED" analysis_vertex.out analysis_rc.out
