#!/bin/bash
# SC4 (second code for E20 single-code rows).  Steps: hat | scan | table | check | runs | ndr | compare | sens
# Heavy steps are meant to be wrapped by the caller with the shared lock:
#   flock <lock> timeout 3600 nice -n 19 bash -c 'ulimit -v 2000000; OMP_NUM_THREADS=1 ./run_all.sh runs'
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
PY="nice -n 19 python3 -I"
what=${1:-all}
if [ "$what" = all ] || [ "$what" = hat ]; then
  { $PY hatavg.py mc 12345; $PY hatavg.py mc 777; } > hatavg_mc.out 2>&1 || exit 1              # Monte Carlo + exact sanity checks of the moments
fi
if [ "$what" = all ] || [ "$what" = scan ]; then
  $PY hatavg.py 3 > /dev/null 2>&1                                # small table so that the programs parse
  ./scan.sh > scan.out 2>&1 || exit 1                             # list of table entries the BMHV runs need
fi
if [ "$what" = all ] || [ "$what" = table ]; then
  $PY hatavg.py keys need_keys.txt > hattab.log 2>&1 || exit 1
fi
if [ "$what" = all ] || [ "$what" = check ]; then
  $PY count.py > count.out 2>&1 || exit 1
  $PY ctcheck.py 2>&1 | grep -v "Time =\|Terms in\|Bytes used\|^ *$" > ctcheck.out || exit 1
fi
if [ "$what" = all ] || [ "$what" = runs ]; then
  for job in "S 1 B P" "R 1 B P" "R 2 B P" "V 1 B P" "V 2 B P" "S 1 B S" "V 1 B S" "V 2 B S" "R 1 B S" "R 2 B S" "G 1 B S"; do
    set -- $job
    $PY run.py $1 $2 $3 $4 > $1$2$3$4.out 2>&1 || { echo "FAILED $job"; exit 1; }
    echo "done $job: $(tail -1 $1$2$3$4.out)"
  done
fi
if [ "$what" = all ] || [ "$what" = ndr ]; then
  for job in "S 1 N S" "V 2 N S" "R 2 N S" "G 1 N S" "S 1 N P" "V 2 N P" "R 2 N P" "G 1 N P" "G 1 B P"; do
    set -- $job
    $PY run.py $1 $2 $3 $4 > $1$2$3$4.out 2>&1 || { echo "FAILED $job"; exit 1; }
    echo "done $job: $(tail -1 $1$2$3$4.out)"
  done
fi
if [ "$what" = all ] || [ "$what" = compare ]; then
  $PY compare.py > compare.out 2>&1 || exit 1
  tail -1 compare.out
fi
if [ "$what" = all ] || [ "$what" = sens ]; then
  # sensitivity: BM's evanescent one-loop S2 gluon counterterm (S2/3ep) Gbar dhat^2 Gbar switched off
  for job in "S 1 B S" "R 2 B S" "V 2 B S"; do
    set -- $job
    SC4_NO_EV=1 $PY run.py $1 $2 $3 $4 > $1$2$3$4x.out 2>&1 || { echo "FAILED $job"; exit 1; }
  done
  $PY nontriv.py > nontriv.out 2>&1
fi
