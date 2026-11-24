#!/bin/bash
# Referee J4f: general-xi direct three-loop groups on lenore, one queue job per graph (5 sites each).
# Usage: ./lenore_submit.sh g051324 [g...]      results: ~/contin_gw_remote/jobs/J4y6ref_dir_<g>/fw/st_xi/dir_*.json
cd "$(dirname "$0")"
R=lenore_remote; RB='~/contin_gw_remote'
for g in "$@"; do
  J=J4y6ref_dir_$g
  D=$(mktemp -d)
  mkdir -p $D/fw
  cp rp.py gr.py wmom3.py y6.py form_hdr.txt $D/
  cp fw/mom3_*.h fw/ct_xi.json fw/two_xi.json $D/fw/
  cat > $D/run.sh <<EOF
# MEM_GB=4
# HOURS=30
cd "\$(dirname "\$0")"
export RJ_REMOTE=1 RJ_XI=xi OMP_NUM_THREADS=1
for s in 0 1 2 3 4; do python3 -I y6.py group $g \$s; done > run_groups.out 2>&1
EOF
  chmod +x $D/run.sh
  ssh $R "mkdir -p $RB/jobs/$J" && rsync -a $D/ $R:$RB/jobs/$J/ && \
    ssh $R "echo $J > $RB/queue/pending/\$(date +%s)_$J" && echo queued $J
  rm -rf $D
  sleep 2
done
