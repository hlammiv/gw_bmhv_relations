"""Track L10: pack FORM chunks into lenore queue jobs and fetch results.

  python3 -I lenore.py pack RUN NJOBS [HOURS]  -> jobs/L10_<RUN>_<j>/ (frm files, hm.h, list.txt, run.sh), rsync, enqueue
  python3 -I lenore.py fetch RUN                -> rsync results back into fw/
Balancing by a cost estimate (file size of the .frm, a proxy).  Job names L10_<run>_<j>; nothing outside
~/contin_gw_remote/jobs/L10_* is written on lenore.
"""
import os, sys, pickle, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
LOC = os.path.join(HERE, 'jobs')
REM = 'lenore_remote'
RJ = '~/contin_gw_remote/jobs'

RUNSH = """# MEM_GB=%d
# HOURS=%d
# Track L10 (GG5) FORM/Forcer chunks; single thread (runner sets nice 19, ulimit, OMP_NUM_THREADS=1)
for f in $(cat list.txt); do
  if [ -e $f.res.ok ]; then continue; fi
  t0=$(date +%%s)
  form -q -p $FORMPATH:. $f.frm > $f.log 2>&1
  rc=$?
  if [ $rc -eq 0 ] && [ -s $f.res ]; then echo $(( $(date +%%s) - t0 )) > $f.res.ok; else echo "FAIL $f rc $rc"; fi
done
echo finished
"""


def pack(run, njobs, hours=24, mem=4, sel=None):
    man = pickle.load(open(os.path.join(FW, run + '.manifest'), 'rb'))
    tags = [t for t, _ in man if not os.path.exists(os.path.join(FW, t + '.res.ok'))
            and 'vx(p1,p2,-Q);' not in open(os.path.join(FW, t + '.frm')).read()]      # two-loop chunks only
    if sel:
        tags = [t for t in tags if t in sel]
    cost = {t: os.path.getsize(os.path.join(FW, t + '.frm')) for t in tags}
    bins = [[] for _ in range(njobs)]
    load = [0] * njobs
    for t in sorted(tags, key=lambda x: -cost[x]):
        j = load.index(min(load))
        bins[j].append(t)
        load[j] += cost[t]
    names = []
    for j, b in enumerate(bins):
        if not b:
            continue
        name = 'L10_%s_%d' % (run, j)
        d = os.path.join(LOC, name)
        os.makedirs(d, exist_ok=True)
        for t in b:
            subprocess.run(['cp', os.path.join(FW, t + '.frm'), d], check=True)
        subprocess.run(['cp', os.path.join(HERE, 'hm.h'), d], check=True)
        open(os.path.join(d, 'list.txt'), 'w').write('\n'.join(b) + '\n')
        open(os.path.join(d, 'run.sh'), 'w').write(RUNSH % (mem, hours))
        names.append(name)
    for name in names:
        subprocess.run(['rsync', '-a', os.path.join(LOC, name) + '/', '%s:%s/%s/' % (REM, RJ, name)], check=True)
    for name in names:
        subprocess.run(['ssh', REM, 'echo %s > ~/contin_gw_remote/queue/pending/$(date +%%s)_%s' % (name, name)], check=True)
        time.sleep(1.1)
    print('queued', names)


def fetch(run):
    out = subprocess.run(['ssh', REM, 'ls -d %s/L10_%s_* 2>/dev/null' % (RJ, run)], capture_output=True, text=True).stdout.split()
    for d in out:
        name = os.path.basename(d)
        subprocess.run(['rsync', '-a', '--include=*.res', '--include=*.res.ok', '--include=*_*.log',
                        '--exclude=*', '%s:%s/%s/' % (REM, RJ, name), FW + '/'], check=True)
        os.makedirs(os.path.join(LOC, name), exist_ok=True)
        subprocess.run(['rsync', '-a', '--include=run.log', '--include=exitcode', '--exclude=*',
                        '%s:%s/%s/' % (REM, RJ, name), os.path.join(LOC, name) + '/'], check=True)
    print('fetched', len(out), 'job dirs')


if __name__ == '__main__':
    if sys.argv[1] == 'pack':
        pack(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 24)
    elif sys.argv[1] == 'fetch':
        fetch(sys.argv[2])
