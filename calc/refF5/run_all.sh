#!/bin/bash
# refF5: referee checks of trackF_vertex.tex (about 10 min single-threaded on an idle machine)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
for s in f1_flat_uv f2_transverse_matrix f3_feynman_dtilde; do
  python -I $s.py > $s.out 2>&1; echo "$s exit $?"
done
