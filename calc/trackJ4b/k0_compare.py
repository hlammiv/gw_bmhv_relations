#!/usr/bin/env python3
"""Track J4b, k0: compare the python trace recursion (pj_lib.tr) with FORM trace4 (k0_traces.frm)."""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
from pj_lib import tr, vec, kk, kl, kp, ll, lp, pp
FORM = os.path.expanduser('~/opt/form/bin/form')
res = subprocess.run(['nice', '-n', '19', FORM, '-q', 'k0_traces.frm'], capture_output=True, text=True, cwd=HERE)
if res.returncode: print(res.stdout, res.stderr); sys.exit(1)
out, cur, buf = {}, None, ''
for ln in res.stdout.splitlines():
    ln = ln.strip()
    if not ln: continue
    if cur is None and '=' in ln: cur, buf = ln.split('=')[0].strip(), ln.split('=', 1)[1]
    else: buf += ln
    if cur is not None and buf.endswith(';'):
        out[cur] = sp.sympify(buf[:-1].replace('^', '**'), locals=dict(kk=kk, kl=kl, kp=kp, ll=ll, lp=lp, pp=pp)); cur = None
K, L, P = vec(k=1), vec(l=1), vec(p=1); KP, LP, Q = vec(k=1, p=1), vec(l=1, p=1), vec(k=1, l=-1)
mine = {'TVg': tr([P, LP, P, L]), 'TVx': tr([Q, P, Q, LP, P, L]), 'TSag': tr([P, L, K, P]),
        'TSax': tr([P, Q, L, Q, K, P]), 'TSbg': tr([KP, LP]), 'TSbx': tr([KP, Q, LP, Q])}
ok = True
for k_, val in mine.items():
    dif = sp.expand(val - out.get(k_, 0)); ok &= (dif == 0)
    print('%-5s python - FORM = %s' % (k_, dif))
print('CHK (gamma_s X gamma^s + 2X, FORM) =', out.get('CHK', 0))
print('ALL TRACES AGREE' if ok and out.get('CHK', 0) == 0 else 'MISMATCH')
