#!/bin/bash
# Track J8b: queue one j8_run.py job on lenore.
# usage: ./j8_submit.sh NAME HOURS MEM_GB <j8_run.py args after OUT.json>
# The job directory ~/contin_gw_remote/jobs/J8b_NAME gets a copy of the code and the FORM traces; output: out.json.
set -e
cd "$(dirname "$0")"
NAME=J8b_$1; HOURS=$2; MEM=$3; shift 3
R=~/contin_gw_remote/jobs/$NAME
ssh lenore_remote "mkdir -p $R"
rsync -a j8_core.py j8_sectors.py j8_traces.py j8_transverse.py j8_run.py traces lenore_remote:$R/
cat > /tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/run_$NAME.sh <<EOF
# MEM_GB=$MEM
# HOURS=$HOURS
cd "\$(dirname "\$0")"
export OMP_NUM_THREADS=1
python3 -I j8_run.py out.json $*
EOF
rsync -a /tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/run_$NAME.sh lenore_remote:$R/run.sh
ssh lenore_remote "chmod +x $R/run.sh; echo $NAME > ~/contin_gw_remote/queue/pending/\$(date +%s)_$NAME"
echo queued $NAME
