#!/bin/bash
# refJ8b: copy finished lenore outputs to lenore_out/<NAME>/ and print the queue state of RJ8b_ jobs.
cd "$(dirname "$0")"
mkdir -p lenore_out
for n in $(ssh lenore_remote 'cd ~/contin_gw_remote/jobs && ls -d RJ8b_* 2>/dev/null'); do
  mkdir -p lenore_out/$n
  rsync -a lenore_remote:contin_gw_remote/jobs/$n/out.json lenore_remote:contin_gw_remote/jobs/$n/run.log lenore_remote:contin_gw_remote/jobs/$n/exitcode lenore_out/$n/ 2>/dev/null
done
ssh lenore_remote 'for q in pending running done; do echo "== $q"; ls ~/contin_gw_remote/queue/$q | grep RJ8b_; done'
