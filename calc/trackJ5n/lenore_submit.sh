#!/bin/bash
# Submit one J5n piece to the lenore queue (see workflow notes).  Usage:
#   ./lenore_submit.sh NAME HOURS MEM_GB "command line run inside calc/trackJ5n on lenore"
# The job directory gets a copy of the code (calc/trackJ5n without fw/, calc/trackM4/form_hdr.txt replaced by the
# lenore small header, calc/refJ5/hatmom.py for ftri.py).  Results: res3_*.pkl in jobs/J5n_NAME/calc/trackJ5n/.
set -e
NAME=J5n_$1; HRS=$2; MEM=$3; CMD=$4
HERE=$(cd "$(dirname "$0")" && pwd)
R=contin_gw_remote
ssh lenore_remote "mkdir -p ~/$R/jobs/$NAME/calc/trackJ5n/fw ~/$R/jobs/$NAME/calc/trackM4 ~/$R/jobs/$NAME/calc/refJ5"
rsync -a --exclude fw --exclude forcer_j5n/forcer --exclude '__pycache__' --exclude '*.pkl' --exclude 'log_*' --exclude 'res3_*' "$HERE/" lenore_remote:$R/jobs/$NAME/calc/trackJ5n/
rsync -a "$HERE/../refJ5/hatmom.py" lenore_remote:$R/jobs/$NAME/calc/refJ5/
ssh lenore_remote "cp ~/$R/form_hdr.txt ~/$R/jobs/$NAME/calc/trackM4/form_hdr.txt; cat > ~/$R/jobs/$NAME/run.sh" <<EOF
# MEM_GB=$MEM
# HOURS=$HRS
cd calc/trackJ5n
export J5N_FORM=\$(command -v form) J5N_FORCER=\$FORMPATH
$CMD
EOF
ssh lenore_remote "echo $NAME > ~/$R/queue/pending/\$(date +%s)_$NAME"
echo "queued $NAME"
