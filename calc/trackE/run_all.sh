#!/bin/sh
# Track E: run every check. Each script exits non-zero if an assertion fails.
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
for s in e1_clifford_nogo.py e2_kk_pv.py e3_lattice_species_2d.py e4_onsager.py e5_gw_gauge_commutator.py; do
  echo "=== $s"; python3 "$s"
done
