"""b2 (Track F9): tables and checks from the b1_tail.py outputs (b1_*.out) and the referee's pure-4D tail
(calc/refF9/r4_l*.out: EE at theta = 0; opposite overall sign convention, corrected here).

Entries: c(e; lam, theta, type) = Im[lam^4 Gamma(K)/K^2], K = lam (cos(theta) e, sin(theta) khat), cc for n = 1.
Predictions of the soft/hard analysis (trackF_twoloop_remainders.tex, Prop. B1), as lam -> infinity:
  (P1) < c >_{e in S^3} -> 0 like lam^-2 at every fixed theta, for EE and cc separately;
  (P2) c_cc(e, theta) / c_EE(e, theta) -> n/2;
  (P3) c(e, theta) / c(e, 0) -> cos^2(theta).
usage: python3 -I b2_analyze.py
"""
import glob, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


D = {}        # (theta, typ, dset, lam, (g_in, n_tau, nT)) -> list of 4 direction values
cur = {}
for fn in sorted(glob.glob(os.path.join(HERE, 'b1_*.out'))):
    for L in open(fn):
        m = re.match(r'lam=(\S+) th=(\S+) (\w+) (\w+) dir=\[.*\]: .*sum=\S+?([+-]\d\.\d+e[+-]\d+)j', L)
        if m:
            cur.setdefault((float(m.group(2)), m.group(3), m.group(4), float(m.group(1))), []).append(float(m.group(5)))
            continue
        m = re.match(r'RESULT lam=(\S+) th=(\S+) (\w+) (\w+) g_in=(\d+) n_tau=(\d+) nT=(\d+)', L)
        if m:
            k = (float(m.group(2)), m.group(3), m.group(4), float(m.group(1)))
            D[k + ((int(m.group(5)), int(m.group(6)), int(m.group(7))),)] = np.array(cur.pop(k)[-4:])
# referee: pure-4D part (EE, theta = 0), sign flipped to this code's convention (checked at lam = 8: b1_check_th0_l8_hi.out)
for lam in (4, 8, 16, 32):
    fn = os.path.join(HERE, '..', 'refF9', f'r4_l{lam}.out')
    v = [-float(re.search(r'sum=\S+?([+-]\d\.\d+e[+-]\d+)j', L).group(1)) for L in open(fn) if 'dir=' in L]
    D[(0.0, 'EE', 'cp', float(lam), ('ref9',))] = np.array(v)


def get(th, typ, ds, lam, prefer=((5, 64, 64), (5, 80, 64), ('ref9',))):
    for q in prefer:
        if (th, typ, ds, lam, q) in D:
            return D[(th, typ, ds, lam, q)]
    return None


# NOTE (after referee F11): this control compares two integrands evaluated on the SAME quadrature rule
# (same rule orders). It tests the integrand, not quadrature convergence. Independent rules (calc/refF11)
# agree with these entries to 2-5e-6 absolute at lam = 8 (about 3e-4 relative on the self-energy class).
print('control: this code vs refF9 at theta = 0, lam = 8, EE (same rule orders: integrand check, not convergence)')
a, b = D.get((0.0, 'EE', 'cp', 8.0, (5, 64, 64))), D[(0.0, 'EE', 'cp', 8.0, ('ref9',))]
if a is not None:
    check('control theta=0 lam=8: same-rule integrand agreement with refF9 to 1e-8', np.abs(a - b).max() < 1e-8, f'max dev {np.abs(a - b).max():.1e}')

print('\n(P1) cross-polytope averages at fixed theta')
for th in (0.0, 45.0, 60.0):
    for typ in ('EE', 'cc'):
        prev = None
        for lam in (4.0, 8.0, 16.0, 32.0):
            v = get(th, typ, 'cp', lam)
            if v is None:
                continue
            avg, mean = v.mean(), np.abs(v).mean()
            fac = '' if prev is None else f'  fall per doubling {prev / abs(avg):.2f}'
            print(f'  theta={th:4.0f} {typ} lam={lam:4.0f}: ' + ' '.join(f'{x:+.5e}' for x in v) + f'  avg={avg:+.3e} mean|.|={mean:.3e} ratio={abs(avg) / mean:.5f}' + fac)
            if prev is not None and lam >= 16:
                # lam^-2 law: factor 4 per doubling; at lam <= 8 the lam^-4 terms still matter (sign change at theta = 60 EE);
                # a faster fall (theta = 60 cc) means a small lam^-2 coefficient, which is allowed.
                # CAVEAT (referee F11): at lam >= 16 these averages (<= 2e-4 of the mean) lie below the 2-5e-6
                # per-entry spread between independent quadrature rules; this check is internal to one rule family.
                # Independently confirmed: |avg|/mean <= 2e-3 at lam = 4..16 and a fall factor 3.6 from lam = 4 to 8.
                check(f'(P1, one rule family) theta={th:.0f} {typ}: average falls by >= 3 per doubling at lam={lam:.0f} (at least lam^-2), ratio to mean < 1e-3',
                      3.0 < prev / abs(avg) and abs(avg) / mean < 1e-3, f'{prev / abs(avg):.2f}; ratio {abs(avg) / mean:.1e}')
            prev = abs(avg)

print('\n(P2) c_cc / c_EE per direction (prediction n/2 = 0.5)')
for th in (0.0, 45.0, 60.0):
    for lam in (4.0, 8.0, 16.0, 32.0):
        a, b = get(th, 'cc', 'cp', lam), get(th, 'EE', 'cp', lam)
        if a is None or b is None:
            continue
        r = a / b
        print(f'  theta={th:4.0f} lam={lam:4.0f}: ' + ' '.join(f'{x:.4f}' for x in r))
        if lam >= 16:
            check(f'(P2) theta={th:.0f} lam={lam:.0f}: cc/EE = 0.5 within 6%', np.abs(r - 0.5).max() < 0.03, f'max dev {np.abs(r - 0.5).max():.4f}')

print('\n(P3) c(e, theta) / c(e, 0) per direction, EE (prediction cos^2(theta))')
for th in (45.0, 60.0):
    for lam in (4.0, 8.0, 16.0, 32.0):
        a, b = get(th, 'EE', 'cp', lam), get(0.0, 'EE', 'cp', lam)
        if a is None or b is None:
            continue
        r = a / b
        c2 = np.cos(np.deg2rad(th)) ** 2
        print(f'  theta={th:4.0f} lam={lam:4.0f}: ' + ' '.join(f'{x:.4f}' for x in r) + f'   (cos^2 = {c2:.4f})')
        if lam >= 16:
            check(f'(P3) theta={th:.0f} lam={lam:.0f}: within 6% of cos^2', np.abs(r / c2 - 1).max() < 0.06, f'max dev {np.abs(r / c2 - 1).max():.4f}')

print('\n24-cell (5-design of S^3) at theta = 45')
for typ in ('EE', 'cc'):
    for lam in (8.0, 16.0):
        vs = [get(45.0, typ, ds, lam) for ds in ('cp', 'h1', 'h2')]
        if any(v is None for v in vs):
            continue
        av = [v.mean() for v in vs]
        allv = np.concatenate(vs)
        print(f'  {typ} lam={lam:.0f}: averages cp={av[0]:+.3e} h1={av[1]:+.3e} h2={av[2]:+.3e}; 24-cell average = {allv.mean():+.3e}, '
              f'mean|.| = {np.abs(allv).mean():.3e}, ratio = {abs(allv.mean()) / np.abs(allv).mean():.5f}')
        print('      h1: ' + ' '.join(f'{x:+.5e}' for x in vs[1]) + '\n      h2: ' + ' '.join(f'{x:+.5e}' for x in vs[2]))
        check(f'24-cell {typ} lam={lam:.0f}: each cross-polytope and the 24-cell average are < 1% of the mean modulus',
              max(abs(x) for x in av) < 0.01 * np.abs(allv).mean())

print('\nquadrature convergence (theta = 45, lam = 8, cc)')
base = D.get((45.0, 'cc', 'cp', 8.0, (5, 64, 64)))
for q in ((6, 96, 96), (5, 64, 96)):
    v = D.get((45.0, 'cc', 'cp', 8.0, q))
    if v is not None and base is not None:
        print(f'  {q}: ' + ' '.join(f'{x:+.6e}' for x in v) + f'  avg={v.mean():+.4e}   (5,64,64): avg={base.mean():+.4e}; max entry change {np.abs(v - base).max():.1e}')
        check(f'convergence {q}: average changes by < 15%', abs(v.mean() - base.mean()) < 0.15 * abs(base.mean()))
if '--tex' in sys.argv:
    def sci(x, d=2):
        m, e = f'{x:.{d}e}'.split('e')
        return f'${m}\\!\\times\\!10^{{{int(e)}}}$'
    print('%% main table')
    for th in (0.0, 45.0, 60.0):
        for typ in ('EE', 'cc'):
            prev = None
            for lam in (4.0, 8.0, 16.0, 32.0):
                v = get(th, typ, 'cp', lam)
                if v is None:
                    continue
                avg, mean = v.mean(), np.abs(v).mean()
                fall = '' if prev is None else f'{prev / abs(avg):.1f}'
                print(f'${th:.0f}^\\circ$ & ${typ}$ & {lam:.0f} & ' + ' & '.join(f'${x * 1e3:+.4f}$' for x in v)
                      + f' & {sci(avg)} & {sci(abs(avg) / mean, 1)} & {fall}\\\\')
                prev = abs(avg)
    print('%% ratios')
    for th in (0.0, 45.0, 60.0):
        for lam in (4.0, 8.0, 16.0, 32.0):
            a, b, c0 = get(th, 'cc', 'cp', lam), get(th, 'EE', 'cp', lam), get(0.0, 'EE', 'cp', lam)
            if b is None:
                continue
            r2 = '--' if a is None else ', '.join(f'{x:.3f}' for x in a / b)
            r3 = '--' if th == 0 else ', '.join(f'{x:.4f}' for x in b / c0)
            print(f'${th:.0f}^\\circ$ & {lam:.0f} & {r2} & {r3}\\\\')
print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
