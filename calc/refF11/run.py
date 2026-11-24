"""refF11 driver.
  tail  lam theta_deg typ  dirset rule [w]   -> lam^2 * Gamma (= lam^4 Gamma/K^2) per direction, SE/V split, average
  xi    ip rule                               -> S_ij of Gamma_LL at the worker's point K_ip
  ctrl  rule                                  -> F7 control (Feynman EE at K0, |Gamma/K^2|)
dirset: 'std' (e_1..e_4), 'rot' (random rotated orthonormal frame, seed 2026), 'mix' (6 directions (f_i+f_j)/sqrt2
of the rotated frame, for the off-diagonal part of the quadratic form), 'k0' (theta = 90: k = 0, one point).
"""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ev
if os.environ.get('SE_H'):
    ev.SE_H = float(os.environ['SE_H']); ev.SE_T = float(os.environ['SE_T'])

BASE = {1: (0.12, 3.0, 4, 0.10, 3.0, 2.6), 2: (0.08, 3.2, 6, 0.07, 3.2, 2.8), 3: (0.055, 3.4, 8, 0.05, 3.4, 3.0)}


class _R(dict):
    def __getitem__(self, key):           # 'L' or 'LgG' (level L of a/T steps, inner order G)
        key = str(key)
        if 'g' in key:
            L, G = key.split('g')
            r = list(BASE[int(L)]); r[2] = int(G)
            if os.environ.get('HT'):
                r[3] = float(os.environ['HT'])
            return tuple(r)
        return BASE[int(key)]


RULES = _R()
qr, _ = np.linalg.qr(np.random.default_rng(2026).normal(size=(4, 4)))
FR = qr.T
DSETS = {'std': np.eye(4), 'rot': FR,
         'mix': np.array([(FR[i] + FR[j]) / np.sqrt(2) for i in range(4) for j in range(i + 1, 4)]),
         'k0': np.zeros((1, 4))}
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results.jsonl')


def save(rec):
    with open(OUT, 'a') as f:
        f.write(json.dumps(rec) + '\n')


mode = sys.argv[1]
if mode == 'tail':
    lam = float(sys.argv[2]); th = np.deg2rad(float(sys.argv[3])); typ = sys.argv[4]; ds = sys.argv[5]
    rl = sys.argv[6]; w = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
    kh2 = (lam * np.sin(th)) ** 2
    if ds == 'k0':
        kh2 = lam ** 2
    vals = []
    dl = DSETS[ds] if len(sys.argv) <= 8 else DSETS[ds][[int(i) for i in sys.argv[8].split(',')]]
    for d in dl:
        t0 = time.time()
        k = lam * np.cos(th) * d
        g = ev.Gamma(k, kh2, w, typ, RULES[rl])
        se = sum(v for s_, v in g.items() if ev.classify(s_) == 'SE') * lam ** 2
        vv = sum(v for s_, v in g.items() if ev.classify(s_) == 'V') * lam ** 2
        vals.append(se + vv)
        print(f'lam={lam} th={sys.argv[3]} {typ} {ds} rule{rl} w={w} dir={np.round(d, 4)}: SE={se.imag:+.6e} V={vv.imag:+.6e} '
              f'sum={(se + vv).imag:+.7e} (maxRe {abs((se + vv).real):.1e})  [{time.time() - t0:.0f}s]', flush=True)
        save(dict(se=[ev.SE_H, ev.SE_T], mode='tail', lam=lam, th=float(sys.argv[3]), typ=typ, ds=ds, rule=rl, w=w, dir=list(d),
                  SE=se.imag, V=vv.imag, tot=(se + vv).imag))
    vals = np.array(vals).imag
    print(f'RESULT lam={lam} th={sys.argv[3]} {typ} {ds} rule{rl}: average={vals.mean():+.4e} mean|.|={np.abs(vals).mean():.4e} '
          f'ratio={abs(vals.mean()) / np.abs(vals).mean():.2e}', flush=True)
elif mode == 'xi':
    ip = int(sys.argv[2]); rl = sys.argv[3]
    POINTS = [(np.array([0.45, 0.25, -0.3, 0.6]), 0.7, 1.0), (np.array([0.45, 0.25, -0.3, 0.6]), 0.0, 1.0),
              (np.array([-0.2, 0.9, 0.5, 0.1]), 2.3, 1.0), (np.array([1.1, -0.4, 0.3, -0.8]), 1.5, 0.4)]
    k, kh2, w = POINTS[ip]
    single = 0.0
    seqsum = {}
    PARTS = ((0, 0), (1, 0), (0, 1), (1, 1))
    if len(sys.argv) > 4:
        PARTS = [PARTS[int(i)] for i in sys.argv[4].split(',')]
    S = {p_: 0.0 for p_ in ((0, 0), (1, 0), (0, 1), (1, 1))}
    for part in PARTS:
        if kh2 == 0 and part != (0, 0):
            S[part] = 0.0; continue
        g = ev.Gamma(k, kh2, w, 'LL', RULES[rl], part=part)
        S[part] = sum(g.values())
        for s_, v in g.items():
            seqsum[s_] = seqsum.get(s_, 0) + v
    single = max(abs(v) for v in seqsum.values())
    tot = sum(S.values())
    print('NOTE: ev.py routing gives the photon momentum (k, -kh) at I1; the physical K-contraction has the opposite sign of the transverse parts: S10_phys = -S10, S01_phys = -S01 (printed values are raw)', flush=True)
    print(f'xi K{ip} rule{rl}: S00={S[(0, 0)].imag:+.5e} S10={np.imag(S[(1, 0)]):+.5e} S01={np.imag(S[(0, 1)]):+.5e} '
          f'S11={np.imag(S[(1, 1)]):+.5e}  sum={np.imag(tot):+.3e} maxRe={max(abs(np.real(v)) for v in S.values()):.1e} '
          f'max|seq|={single:.4e} |sum|/max|seq|={abs(tot) / single:.2e} |sum|/|S00|={abs(tot) / max(abs(S[(0, 0)]),1e-300):.2e}  phys_sum={np.imag(S[(0,0)]-S[(1,0)]-S[(0,1)]+S[(1,1)]):+.3e}', flush=True)
    save(dict(se=[ev.SE_H, ev.SE_T], mode='xi', ip=ip, rule=rl, S=[float(np.imag(S[p])) for p in ((0, 0), (1, 0), (0, 1), (1, 1))],
              single=float(single)))
elif mode == 'ctrl':
    rl = sys.argv[2]
    k0 = np.array([0.45, 0.25, -0.3, 0.6])
    for kh2 in (0.7, 0.0):
        g = ev.Gamma(k0, kh2, 1.0, 'EE', RULES[rl])
        v = sum(g.values()) / (k0 @ k0 + kh2)
        print(f'ctrl rule{rl} kh2={kh2}: Gamma/K^2 = {v:.6e} |.|={abs(v):.5e}', flush=True)
        save(dict(mode='ctrl', rule=rl, kh2=kh2, re=v.real, im=v.imag))
