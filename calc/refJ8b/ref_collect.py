"""refJ8b collection: D_B(0;z) from out/*.json and lenore_out/*/out.json, plus own D_C (ref_oneloop values),
prints D_B + D_C + 2 per file.  usage: ./ref_fetch.sh; python3 -I ref_collect.py out/*.json lenore_out/*/out.json"""
import json, sys
DC = {0.1: 0.09692152, 0.3: 0.28060935, 1.0: 0.83184251, 3.0: 1.87545774, 10.0: 3.20626786}
DCn = {-0.6: 0.535261, -0.4: 0.606046, -0.2: 0.700208, -0.1: 0.760058}
for f in sys.argv[1:]:
    try:
        r = json.load(open(f))
    except Exception as e:
        print(f, 'unreadable', e); continue
    P = r['parts']; key = 'finite' if (r['mode'] == 'cs' and r['n'] == 0) else 'value'
    need = ['SE1_EE', 'CR_EE'] + ([] if r['brane'] else ['SE1_cc', 'CR_cc'])
    miss = [k for k in need if k not in P]
    DB = sum((2 if k.startswith('SE1') else 1) * P[k][key] for k in need if k in P)
    dc = 0.0 if r['brane'] else (DC.get(r['z']) if r['n'] == 0 else (DCn.get(r['n']) if r['z'] == 1 else None))
    s = f"{f}: z={r['z']} w={r['w']} n={r['n']} grid=({r['Nu']},{r['Nr']},{r['Ns']}) brane={r['brane']} D_B={DB:+.7f}"
    if dc is not None and not miss:
        s += f" D_C={dc:+.7f} S={DB+dc:+.7f} S+2={DB+dc+2:+.2e}"
    s += ' parts: ' + ' '.join(f"{k}={v[key]:+.7f}" for k, v in P.items())
    if miss: s += ' MISSING ' + ','.join(miss)
    print(s)
