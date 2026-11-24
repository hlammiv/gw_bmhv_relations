#!/bin/bash
# Track L10 (GG5): complete pipeline.  Local steps run under the shared lock (runlocal.sh); the two-loop FORM
# chunks were run on lenore (lenore.py pack/fetch; job names L10_<run>_<j>), or locally with runlocal.sh RUN L2.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -I moments.py test > moments_test.out      # Weingarten moments: closed forms and Monte Carlo
python3 -I moments.py 6                            # hm.h
python3 -I gen.py > graphs.out                     # graph enumeration (graphs.pkl)
for r in bb bh hb hh hb2 bh2; do python3 -I run.py make $r 1; done
for r in bb bh hb hh hb2 bh2; do ./runlocal.sh $r L1; done          # one-loop graphs and counterterm graphs
for r in bb bh hb hh hb2 bh2; do ./runlocal.sh $r L2; done          # two-loop graphs (all chunks < 1 min)
# (lenore.py pack/fetch can ship the two-loop chunks to the lenore queue; not needed: total CPU about 37 min)
# one-loop pure-YM test of the soft-momentum expansion K2 (IR contamination of B1, B2):
L10_CLASSES=l1 python3 -I run.py make hb-t1 1; L10_CLASSES=l1 python3 -I run.py make hb2-t1 1
./runlocal.sh hb-t1; ./runlocal.sh hb2-t1
for r in bb bh hb hh hb2 bh2 hb-t1 hb2-t1; do python3 -I run.py parse $r; done
# GG5 revision: counterterm class again with BM's finite GGG coefficient c3 (1/6) and Tr_R[T^4] coefficient c4 (1)
# symbolic (gen.py), merged into res_RUN.pkl after checking equality at c3 = 1/6, c4 = 1 (merge_ct.out).
# (With a fresh run_all the main runs above already carry c3, c4; the -c runs then only repeat the check.)
for r in bb bh hb hh hb2 bh2; do L10_CLASSES=ct python3 -I run.py make $r-c 1; ./runlocal.sh $r-c L1; python3 -I run.py parse $r-c; done
python3 -I merge_ct.py bb bh hb hh hb2 bh2 > merge_ct.out
python3 -I analysis.py bb bh hb hh hb2 bh2 hb-t1 hb2-t1 > analysis.out
python3 -I finite.py bb bh hb hh bh2 hb2 > finite.out
