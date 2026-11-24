#!/bin/bash
# Track K2 (J10): run from this directory; total about 2-3 min single thread.
# Long jobs go through the shared lock (see notes/workflow): wrap with
#   flock <lock> timeout 3600 nice -n 19 bash -c 'ulimit -v 2000000; OMP_NUM_THREADS=1 ./run_all.sh'
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -I k2b_dr.py      > /dev/null   # writes k2b_output.txt (Delta r, Delta r_5, literature, Fierz)
python3 -I k2c_rismom.py  > /dev/null   # writes k2c_output.txt (full-momentum RI-(S)MOM, Landau, N = 3)
echo done
