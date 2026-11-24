#!/bin/sh
# Track J4b: independent second code for the photon result of the J4 mode rule (B9).  python3 + sympy, FORM only
# for the trace cross-check.  Shares no code or term lists with calc/trackH, calc/trackJ4, calc/refJ4.
# One process at a time, nice 19, 2 GB.  Total about 4 min.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
ulimit -v 2000000
nice -n 19 python3 -I k0_compare.py      > k0_compare.out 2>&1      # python traces vs FORM trace4
nice -n 19 python3 -I k1_photon_rule.py  > k1_photon_rule.out 2>&1  # rule, pieces, H2, soft factorization, direct ct
nice -n 19 python3 -I k2_power_term.py   > k2_power_term.out 2>&1   # mu^2 p^2 power term (outer UV at fixed mu)
grep -h "AGREE\|MISMATCH\|RULE\|LITERAL\|sum =\|factorisation" k0_compare.out k1_photon_rule.out
