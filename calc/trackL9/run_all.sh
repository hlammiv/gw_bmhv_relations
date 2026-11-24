#!/bin/bash
# Track L9 (GG4): two-loop BMHV evanescent singular counterterms of GGG, rho G c and cbar G c in the S2 colours,
# general xi.  FORM 4.3.1 + Forcer, one thread, small buffers (calc/trackM4/form_hdr.txt).
#   RGC   rho(p) G(0) c(p)      lam(:4)   ~1 min
#   RGC2  rho(p) G(p) c(0)      lam(:4)   ~1 min
#   CGC   cbar(p) G(0) c(p)     lam(:4)   <1 min   (identity Gamma_cbarGc = p.Gamma_rhoGc)
#   GGGE  GGG at (p,-p,0), d-dim external indices, lam(:2), 19 projections   (~2.5 h CPU in total, see runs.log)
# Usage: ./run_all.sh [all|runs|ggge|analysis].  Heavy steps must be wrapped by the caller with the shared lock
# (flock ... timeout 3600 nice -n 19, ulimit -v 2000000); bg_ggge.sh does this in <1 h pieces for GGGE (FORM results
# are cached in fw/ with .res.ok markers, so an interrupted run resumes; L9_SPLIT=1, set by bg_ggge.sh, runs uncached
# chunks one projection per FORM job).  Order used for the results: ./bg_ggge.sh; ./run_all.sh ggge; ./run_all.sh analysis.
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
PY="nice -n 19 python3 -I -u"
what=${1:-all}
if [ "$what" = all ] || [ "$what" = runs ]; then
  for job in "RGC B Q 2,c" "RGC2 B Q 2,c" "CGC B Q 2,c"; do
    set -- $job
    $PY run.py $@ > run_$1$2$3.out 2>&1 || { echo "FAILED $job"; exit 1; }
    echo "done $job: $(tail -1 run_$1$2$3.out)"
  done
fi
if [ "$what" = all ] || [ "$what" = ggge ]; then
  # all orders in one call (one-loop, two-loop, one-loop x counterterm); uses the fw/ cache if bg_ggge.sh ran
  $PY run.py GGGE B Q 1,2,c > run_GGGEBQ.out 2>&1 || { echo "FAILED GGGE"; exit 1; }
  echo "done GGGE: $(tail -1 run_GGGEBQ.out)"
fi
if [ "$what" = all ] || [ "$what" = analysis ]; then
  $PY analysis.py > analysis.out 2>&1 || exit 1
  grep -c PASS analysis.out; grep FAIL analysis.out
fi
