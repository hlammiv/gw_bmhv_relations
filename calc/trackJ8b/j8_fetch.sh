#!/bin/bash
# Track J8b: copy finished lenore job outputs into lenore_results/<NAME>/ (out.json, run.log, exitcode).
cd "$(dirname "$0")"
mkdir -p lenore_results
for d in $(ssh lenore_remote 'ls -d ~/contin_gw_remote/jobs/J8b_* 2>/dev/null'); do
  n=$(basename $d)
  mkdir -p lenore_results/$n
  rsync -a lenore_remote:$d/out.json lenore_remote:$d/run.log lenore_remote:$d/exitcode lenore_results/$n/ 2>/dev/null
done
ssh lenore_remote 'for q in pending running done; do echo "== $q"; ls ~/contin_gw_remote/queue/$q | grep J8b_; done'
