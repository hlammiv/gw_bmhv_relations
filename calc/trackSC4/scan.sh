#!/bin/bash
# collect the hat-moment table entries needed by all BMHV runs
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
: > need.txt
for job in "S 1 B P" "V 1 B P" "V 2 B P" "R 1 B P" "R 2 B P" "S 1 B S" "V 1 B S" "V 2 B S" "R 1 B S" "R 2 B S" "G 1 B S" "GG 1 B S" "GGG 1 B S" "GG 1 B P"; do
  set -- $job
  python3 -I run.py $1 $2 $3 $4 scan 2>&1 | grep NEED | sed 's/NEED //' >> need.txt
done
python3 -I -c "
import ast
ks=set()
for l in open('need.txt'):
    ks|=set(ast.literal_eval(l))
mx=max(sum(k[:3]) for k in ks)
print('entries', len(ks), 'max X-degree', mx)
open('need_keys.txt','w').write('\n'.join(' '.join(map(str,k)) for k in sorted(ks))+'\n')
"
