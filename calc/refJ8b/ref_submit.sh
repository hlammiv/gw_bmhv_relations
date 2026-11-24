#!/bin/bash
# refJ8b: queue one ref_int.py job on lenore.  usage: ./ref_submit.sh NAME HOURS MEM_GB <ref_int.py args after OUT.json>
set -e
cd "$(dirname "$0")"
NAME=RJ8b_$1; HOURS=$2; MEM=$3; shift 3
R=contin_gw_remote/jobs/$NAME
SP=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad
ssh lenore_remote "mkdir -p ~/$R"
rsync -a ref_lib.py ref_int.py ref_int_raw.py summ.py lenore_remote:$R/
cat > $SP/run_$NAME.sh <<EOT
# MEM_GB=$MEM
# HOURS=$HOURS
cd "\$(dirname "\$0")"
export OMP_NUM_THREADS=1
python3 -I ${SCRIPT:-ref_int.py} out.json $*
EOT
rsync -a $SP/run_$NAME.sh lenore_remote:$R/run.sh
ssh lenore_remote "chmod +x ~/$R/run.sh; echo $NAME > ~/contin_gw_remote/queue/pending/\$(date +%s)_$NAME"
echo queued $NAME
