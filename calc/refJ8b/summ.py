import os as _o, sys as _s; _s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import json, sys
for f in sys.argv[1:]:
    r = json.load(open(f)); P = r['parts']
    line = f"{f}: z={r['z']} w={r['w']} n={r['n']} grid=({r['Nu']},{r['Nr']},{r['Ns']}) eps={r['eps']} brane={r['brane']}"
    print(line)
    key = 'finite' if (r['mode'] == 'cs' and r['n'] == 0) else 'value'
    tot = 0; pole = 0
    for k, v in P.items():
        mult = 2 if k.startswith('SE1') and 'SE2_' + k[4:] not in P else 1
        tot += mult * v[key]; pole += mult * v.get('pole', 0)
        print(f"   {k:8s} {key}={v[key]:+.7f} pole={v.get('pole', float('nan')):+.3e} sec={v['sec']:.0f}")
    print(f"   D_B (SE1 counted twice) = {tot:+.7f}   pole sum = {pole:+.2e}")
