"""collect (J1c): parse the RESULT lines of all *.out files in this directory and print the tables used in
derivation/trackF/trackF_box_fourlegs.tex, with the pass criteria.  Exits non-zero if a criterion fails.
Criteria: (Z4) for each (omega, q) the max over legs of dev_j falls with order and is < 1e-4 at the highest order
(points with several orders) / < 5e-4 for points with one referee order (n = 8; F13's Y3 level was 1-3e-4); |dk.A| > 0.1 (non-trivial pieces);
(spec) defect < 1e-5 at the highest order, falling; (rays) |48 pi^2 X - (-6, 0, -6)| < 1e-4 at s = 0.001, perp < 1e-6;
(T) |X/C + 3| < 1e-5 at s = 0.001; (U2) deviations fall with s."""
import glob, os, re, sys
here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
fails = []


def chk(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)


lines = []
for f in sorted(glob.glob('*.out')):
    for ln in open(f):
        if ln.startswith('RESULT'):
            lines.append((f, ln.strip()))

fl = lambda s: [float(x) for x in re.findall(r'[-+]?\d+\.\d+(?:e[-+]\d+)?', s)]

# ---- Z4 / Y4 Khat = 0 four bulk legs
print('Khat = 0 box, four bulk legs: max_j dev_j')
rows = {}
for f, ln in lines:
    m = re.match(r'RESULT (Z4|Y4)(?: (W|M) n=(\d+))? w=([\d.]+) q=([\d.]+)(?: order=(\d+))?: (.*)', ln)
    if not m:
        continue
    cfg, ms, n, w, q, o, rest = m.groups()
    code = 'ref' if n else 'wrk'
    order = int(n or o)
    dev = max(fl(rest.split('dev_j =')[1].split(';')[0]))
    dka = float(re.search(r'\|dk\.A\| = ([\d.]+)', rest).group(1))
    kU = float(re.search(r'\|khat\.U\| = ([\d.]+)', rest).group(1))
    dA = float(re.search(r'\|A-A4D\|/\|A4D\| = ([\d.]+)', rest).group(1))
    rows.setdefault((cfg, code, float(w), float(q)), {})[order] = (dev, dka, kU, dA)
for key in sorted(rows):
    d = rows[key]; os_ = sorted(d)
    print(f'  {key[0]} {key[1]} (w, q) = ({key[2]}, {key[3]}): ' + ', '.join(f'o{o}: {d[o][0]:.1e}' for o in os_)
          + f';  |dk.A| = {d[os_[-1]][1]:.3f}, |khat.U| = {d[os_[-1]][2]:.3f}, |A-A4D|/|A4D| = {d[os_[-1]][3]:.3f}')
    thr = 1e-4 if len(os_) > 1 else 5e-4      # a single order (referee n = 8 only): F13's n = 8 level, 1-3e-4 (Y3)
    ok = d[os_[-1]][0] < thr and all(d[b][0] < d[a][0] for a, b in zip(os_[:-1], os_[1:])) and d[os_[-1]][1] > 0.1
    chk(f'{key[0]} {key[1]} {key[2:]}: Delta_j = Delta_j(4D)', ok)
# pieces agree between codes (same configuration Z4, same momenta W)
for key in sorted(rows):
    if key[0] == 'Z4' and key[1] == 'ref' and ('Z4', 'wrk', key[2], key[3]) in rows:
        a = rows[key][max(rows[key])]; b = rows[('Z4', 'wrk', key[2], key[3])]
        b = b[max(b)]
        chk(f'Z4 {key[2:]}: pieces |dk.A|, |khat.U|, |A-A4D| equal in both codes', all(abs(x - y) <= 1.5e-3 for x, y in zip(a[1:], b[1:])),
            f'ref {a[1:]}, worker {b[1:]}')

# ---- spectators
print('\ntransversely polarized spectator: |Delta|/|Delta4D|')
spec = {}
for f, ln in lines:
    m = re.match(r'RESULT (\w+) (?:W n=(\d+) )?spec (.*?): \|Delta\|/\|Delta4D\| = ([\d.e+-]+) (.*)', ln)
    if m:
        cfg, n, what, val, rest = m.groups()
        if n is None:
            o = int(re.search(r'order=(\d+)', what).group(1)); code = 'wrk'; what = what.split(' w=')[0]
        else:
            o = int(n); code = 'ref'
        spec.setdefault((cfg, code, what), {})[o] = (float(val), rest)
for key in sorted(spec):
    d = spec[key]; os_ = sorted(d)
    print(f'  {key[0]} {key[1]} {key[2]}: ' + ', '.join(f'o{o}: {d[o][0]:.1e}' for o in os_) + f'  {d[os_[-1]][1]}')
    chk(f'{key}: defect vanishes', d[os_[-1]][0] < 1e-5 and (len(os_) == 1 or d[os_[-1]][0] < d[os_[0]][0]))

# ---- box rays
print('\nbox rays (referee code): 48 pi^2 X_j at the smallest s')
for f, ln in lines:
    m = re.match(r'RESULT (B\d) n=\d+ s=0\.001\s*: (.*)', ln)
    if m:
        for leg, perp, a, b, c in re.findall(r'leg (\d): perp ([\d.e+-]+), 48pi\^2 X = \(([-+\d.]+), ([-+\d.]+), ([-+\d.]+)\)', m.group(2)):
            dv = max(abs(float(a) + 6), abs(float(b)), abs(float(c) + 6))
            print(f'  {m.group(1)} leg {leg}: perp {perp}, X = ({a}, {b}, {c})')
            chk(f'{m.group(1)} leg {leg}: X = (-6, 0, -6), longitudinal', dv < 1e-4 and float(perp) < 1e-6, f'{dv:.1e}')
    m = re.match(r'RESULT (B\d) WI s=0\.001: leg (\d): 48pi\^2 \(contact - k\.A\)/w_j = \(([-+\d.]+), ([-+\d.]+), ([-+\d.]+)\)', ln)
    if m:
        dv = max(abs(float(m.group(3)) + 6), abs(float(m.group(4))), abs(float(m.group(5)) + 6))
        chk(f'{m.group(1)} leg {m.group(2)}: WI projection = (-6, 0, -6)', dv < 1e-4, f'{dv:.1e}')

# ---- triangle rays
print('\ntriangle rays (referee code): X/C at s = 0.001')
for f, ln in lines:
    m = re.match(r'RESULT (T\d) n=\d+ s=0\.001\s*: (.*)', ln)
    if m:
        for leg, perp, x in re.findall(r'leg (\d): perp ([\d.e+-]+), X/C = ([-+\d.]+)', m.group(2)):
            chk(f'{m.group(1)} leg {leg}: X/C = -3', abs(float(x) + 3) < 1e-5 and float(perp) < 1e-6, f'X/C {x}, perp {perp}')

# ---- two transverse legs
print('\ntwo transversely polarized legs (referee code)')
u2 = {}
for f, ln in lines:
    m = re.match(r'RESULT U2 (\w+) n=(\d+) s=([\d.]+)\s*: \|A\^aa - A\^00\(khat=0\)\|/\|A\| = ([\d.e+-]+), \|A\^\(a!=b\)\|/\|A\| = ([\d.e+-]+)', ln)
    if m:
        u2.setdefault((m.group(1), int(m.group(2))), []).append((float(m.group(3)), float(m.group(4)), float(m.group(5))))
    m = re.match(r'RESULT U2 (\w+) n=(\d+) khat=0: (.*)', ln)
    if m:
        print(f'  {m.group(1)} n = {m.group(2)}: {m.group(3)}')
for key, v in sorted(u2.items()):
    v.sort(reverse=True)
    print(f'  {key}: ' + ', '.join(f's={s}: dev {d:.1e}, off {o:.1e}' for s, d, o in v))
    chk(f'U2 {key}: continuous and diagonal (fall with s)', v[-1][1] < v[0][1] / 20 and v[-1][2] < v[0][2] / 20 and v[-1][1] < 2e-4)

print('\nFAILURES:', fails if fails else 'none')
sys.exit(1 if fails else 0)
