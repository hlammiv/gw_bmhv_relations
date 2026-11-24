#!/bin/bash
# usage: lenore_submit.sh NAME SCHEME GROUPS...   (copies own code + fw/hm6.h, enqueues one single-thread job)
set -e
cd "$(dirname "$0")"
NAME=$1; shift; SCH=$1; shift
J=/tmp/claude-1000/-home-hlamm-Desktop-Ideas-contin-gw/782ff114-7d0e-4322-9fd6-08e4e2785a4e/scratchpad/rj5n_jobs/$NAME
mkdir -p $J/fw
cp engF.py graphsF.py run3.py hm.py form_hdr_ws.txt $J/
cat > $J/run.sh <<EOS
# MEM_GB=4
# HOURS=24
cd "\$(dirname "\$0")"
export FORMBIN=form FORCERDIR=\$FORMPATH FORMHDR=\$PWD/form_hdr_ws.txt HMFILE=hm5.h
(cd fw && python3 -I ../hm.py 5 > hm5.log 2>&1)
python3 -I run3.py $SCH $@ > out.log 2>&1
EOS
rsync -a $J/ lenore_remote:contin_gw_remote/jobs/RJ5n_$NAME/
ssh lenore_remote "echo RJ5n_$NAME > ~/contin_gw_remote/queue/pending/\$(date +%s)_RJ5n_$NAME"
echo submitted RJ5n_$NAME
