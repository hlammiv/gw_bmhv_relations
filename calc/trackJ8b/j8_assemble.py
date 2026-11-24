"""Track J8b assembly: turn j8_run.py outputs (JSON) into the test of omega independence.

usage: python3 -I j8_assemble.py FILE_OR_DIR [...]
Each JSON holds, per (sequence, polarization), the Hepp-sector sums 'bulk' and 'g0' of the z d_z pi^(2) density
(units (e^2/16pi^2)^2).  At n = 0 (complex step, mode cs):
    pole   = sum Re g0                       (coefficient of -2/n; must vanish: Z1 = Z2 in the sum of graphs)
    D_B(0) = sum [Re bulk - 2 Im g0 / h]     (bare two-loop graphs, O(n^0) of z d_z pi^(2))
    D_C    = -6 z d_z r(z)                   (delta-omega counterterm graph, j8_oneloop.py)
Prediction (omega independence up to local terms, i.e. two-loop QED of one Weyl fermion):
    D_B(0; z) + D_C(z) = -2  for every z  (= (3 e^2/16pi^2) x the one-loop -2/3).
Results from several JSON files with the same (z, w, flat, ny, nT, eps) and disjoint parts are merged.
Rows with missing parts print only the finished parts; the sums (pole, D_B, D_B+D_C) are suppressed ('n/a').
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import glob
import json
import sys
from collections import defaultdict

ALL = {f'{s}_{t}' for s in ('SE1', 'SE2', 'CR') for t in ('EE', 'cc')}


def load(paths):
    files = []
    for p in paths:
        files += sorted(glob.glob(_os.path.join(p, '**', '*.json'), recursive=True)) if _os.path.isdir(p) else [p]
    groups = defaultdict(dict)
    for f in files:
        try:
            r = json.load(open(f))
        except Exception:
            continue
        if 'parts' not in r or r.get('which', 1) != 1 or r.get('proj', 'P') != 'P':
            continue
        key = (r['z'], r['n'], r['mode'] + ('_raw%d' % r['raw'] if r.get('raw') else ''), r.get('w', 1.0),
               r.get('flat', False), r['ny'], r['nT'], r.get('eps', 1e-4))
        for k, v in r['parts'].items():
            groups[key][k] = (v, r['h'])
    return groups


def main(paths):
    import j8_oneloop as O
    groups = load(paths)
    rows = []
    finite_n = []
    for key in sorted(groups, key=lambda k: (k[4], k[0], k[3], k[5], k[6], -k[7])):
        z, n, mode, w, flat, ny, nT, eps = key
        parts = groups[key]
        need = {p for p in ALL if not (flat and p.endswith('_cc'))}
        if n != 0.0:
            missing = need - set(parts)
            val = sum((complex(*v['bulk']) - 2 / (n + (1j * h if mode.startswith('cs') else 0)) * complex(*v['g0'])).real
                      for v, h in parts.values())
            DC = 0.0 if flat else O.DC_n(z * w, w, n)
            finite_n.append((key, val, DC, missing))
            continue
        missing = need - set(parts)
        pole = sum(v['g0'][0] for v, h in parts.values())
        fin = sum(v['bulk'][0] - 2 * v['g0'][1] / h for v, h in parts.values())
        per = {k: v['bulk'][0] - 2 * v['g0'][1] / h for k, (v, h) in parts.items()}
        if flat:
            DC = 0.0
        else:
            DC = -6 * O.r_and_dr(z * w, w)[1]
        rows.append((key, pole, fin, DC, missing, per))
    print(f"{'flat':>5} {'z':>6} {'w':>5} {'ny':>3} {'nT':>3} {'eps':>7} {'pole(sum g0)':>14} {'D_B(0)':>12} {'D_C':>10} {'D_B+D_C':>10} {'+2':>9}  missing")
    for key, pole, fin, DC, missing, per in rows:
        z, n, mode, w, flat, ny, nT, eps = key
        tot = fin + DC
        if missing:
            print(f"{str(flat):>5} {z:6.2f} {w:5.2f} {ny:3d} {nT:3d} {eps:7.0e} {'n/a':>14} {'n/a':>12} {DC:+10.6f} {'n/a':>10} {'n/a':>9}  {','.join(sorted(missing))}")
        else:
            print(f"{str(flat):>5} {z:6.2f} {w:5.2f} {ny:3d} {nT:3d} {eps:7.0e} {pole:+14.6e} {fin:+12.6f} {DC:+10.6f} {tot:+10.6f} {tot + 2:+9.2e}  -")
        print('        per part (finite): ' + ', '.join(f'{k}={v:+.5f}' for k, v in sorted(per.items())))
    if finite_n:
        print('\nfinite n (direct, Re n < 0): S(n) = D_B(n) + D_C(n); S(n) -> -2 as n -> 0 is the prediction')
        print(f"{'flat':>5} {'mode':>8} {'z':>6} {'w':>5} {'n':>6} {'ny':>3} {'nT':>3} {'D_B(n)':>12} {'D_C(n)':>10} {'S(n)':>10}  missing")
        for key, val, DC, missing in sorted(finite_n, key=lambda r: (r[0][4], r[0][0], r[0][1], r[0][2])):
            z, n, mode, w, flat, ny, nT, eps = key
            if missing:
                print(f"{str(flat):>5} {mode:>8} {z:6.2f} {w:5.2f} {n:6.2f} {ny:3d} {nT:3d} {'n/a':>12} {DC:+10.6f} {'n/a':>10}  {','.join(sorted(missing))}")
            else:
                print(f"{str(flat):>5} {mode:>8} {z:6.2f} {w:5.2f} {n:6.2f} {ny:3d} {nT:3d} {val:+12.6f} {DC:+10.6f} {val + DC:+10.6f}  -")
    return rows


if __name__ == '__main__':
    main(sys.argv[1:] or ['pilot', 'lenore_results'])
