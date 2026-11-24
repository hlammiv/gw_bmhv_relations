#!/bin/bash
# run all FORM jobs (call under the shared lock)
cd "$(dirname "$0")/fw"
for f in $(cat ../jobs.txt); do
  s=$(date +%s); ~/opt/form/bin/form -p ~/opt/src/forcer -q $f > ${f%.frm}.log 2>&1; echo "$f $? $(( $(date +%s)-s ))s"
done
