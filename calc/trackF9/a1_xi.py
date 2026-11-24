"""a1 (Track F9): the xi (longitudinal) part of the two-loop gamma5-odd three-photon function of theory B at fixed
internal photon momentum K = (k, kh).  Photon propagator [delta_MN - (1-xi) K_M K_N / K^2] / K^2, so
     Gamma_xi(K) = -(1-xi) Gamma_LL(K) / K^4,   Gamma_LL = loop with both internal vertices contracted with K.
Claim (trackF_twoloop_odd.tex, Prop. 2, proved, never computed): Gamma_LL(K) = 0 pointwise in K.

(0) control: the Feynman-gauge EE amplitude of Track F7 t2 (|Gamma| = 1.08e-2 at kh^2 = 0.7, 2.897e-2 at kh = 0).
(1) Gamma_LL at several K, generic off-shell external momenta and random polarizations: sum of the 24 sequences
    against the largest single sequence and against the four sub-sums (4D x 4D, 4D x transverse, transverse x 4D,
    transverse x transverse), at increasing quadrature order.  The zero is a quadrature-level statement: it must
    fall with the order (not necessarily monotonically: the error can change sign between orders).  Two rules:
    the Duffy rule (exponential convergence for massless lines) and the layer rule (algebraic at moderate K).
(2) the zero is a cancellation: S00 = -S10 = -S01 = S11 != 0 (contracting ONE photon end already gives zero for either
    part of the other end, so S00 + S10 = 0 = S01 + S11 and S00 + S01 = 0 = S10 + S11).  Non-triviality: the pure 4D
    contraction k_mu k_nu Gamma^{mu nu} = S00 alone is nonzero (for kh != 0), and so is S00 + S11.
Results of each (rule, order) are stored in a1_xi_data.json; the checks use all stored orders of the chosen rule
(so the orders can be run in separate chunks).
usage: python3 -I a1_xi.py [layer] [orders...]     (no orders: analysis of the stored results only)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import f9_common as FC

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


args = sys.argv[1:]
LAYER = bool(args) and args[0] == 'layer'
if LAYER:
    args = args[1:]
orders = [int(a) for a in args]


def SPEC(order):
    """Duffy rule of the given order, or (layer) the logistic-in-a rule with inner Duffy order and 12*order tau nodes"""
    return ('layer', order, 12 * order, 16.0) if LAYER else ('duffy', order)


rng = np.random.default_rng(1)
p1 = np.array([0.3, -0.5, 0.2, 0.4]); p2 = np.array([-0.6, 0.1, 0.35, -0.2])
p = np.array([p1, p2, -p1 - p2])
ep = rng.normal(size=(3, 4))
seqs = FC.sequences()

# (0) control against F7 t2
k0 = np.array([0.45, 0.25, -0.3, 0.6])
for kh2, ref in (((0.7, 1.08e-2), (0.0, 2.897e-2)) if orders else ()):
    v = sum(FC.F_seq('EE', s, k0, kh2, p, [ep], spec=('duffy', 3))[0] for s in seqs) / (k0 @ k0 + kh2)
    check(f'(0) EE control kh^2={kh2}', abs(abs(v) - ref) < 0.02 * ref, f'|Gamma| = {abs(v):.4e} (F7: {ref:.3e})')


def split(typ, seq, k, kh2, w, spec):
    """the four vertex-type parts (c1^i c2^j) of one LL sequence"""
    v = FC.F_seq(typ, seq, k, kh2, p, [ep], w=w, spec=spec, split=True)[:, 0]
    return {(0, 0): v[0], (1, 0): v[1], (0, 1): v[2], (1, 1): v[3]}


POINTS = [(np.array([0.45, 0.25, -0.3, 0.6]), 0.7, 1.0),
          (np.array([0.45, 0.25, -0.3, 0.6]), 0.0, 1.0),
          (np.array([-0.2, 0.9, 0.5, 0.1]), 2.3, 1.0),
          (np.array([1.1, -0.4, 0.3, -0.8]), 1.5, 0.4)]
import json
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'a1_xi_data.json')
store = json.load(open(DATA)) if os.path.exists(DATA) else {}
RULE = 'layer' if LAYER else 'duffy'
IJ = ((0, 0), (1, 0), (0, 1), (1, 1))
for order in orders:
    for ip, (k, kh2, w) in enumerate(POINTS):
        parts = [split('LL', s, k, kh2, w, SPEC(order)) for s in seqs]
        tot = [sum(pp[ij] for pp in parts).imag for ij in IJ]
        re = max(abs(sum(pp[ij] for pp in parts).real) for ij in IJ)
        single = max(abs(sum(pp.values())) for pp in parts)
        store[f'{RULE},{order},{ip}'] = dict(sub=tot, single=single, maxre=re)
        json.dump(store, open(DATA, 'w'), indent=1)
        print(f'computed K{ip} {RULE} order {order}', flush=True)
have = sorted(set(int(kk.split(',')[1]) for kk in store if kk.startswith(RULE + ',')))
print(f'\nrule {RULE}; orders stored: {have}.  Entries are imaginary parts (real parts vanish identically).')
for ip, (k, kh2, w) in enumerate(POINTS):
    print(f'K{ip}: k={k} kh^2={kh2} w={w}')
    seqv = []
    for order in have:
        e = store.get(f'{RULE},{order},{ip}')
        if e is None:
            continue
        S = e['sub']; full = sum(S)
        seqv.append((order, full, e['single'], S))
        print(f'   order {order}: Gamma_LL = {full:+.3e}   max|seq| = {e["single"]:.3e}   S00={S[0]:+.4e} S10={S[1]:+.4e} '
              f'S01={S[2]:+.4e} S11={S[3]:+.4e}   |Gamma_LL|/max|seq| = {abs(full) / e["single"]:.1e}')
    if len(seqv) < 2:
        continue
    r = [abs(f) / sg for _, f, sg, _ in seqv]
    o, f, sg, S = seqv[-1]
    big = max(abs(x) for x in S)
    check(f'(1) K{ip}: Gamma_LL -> 0 with the quadrature order (last < 5e-3 and < 0.3 x first)', r[-1] < 5e-3 and r[-1] < 0.3 * r[0],
          '|sum|/max|seq|: ' + ' -> '.join(f'{x:.1e}' for x in r) + f'; at order {o} |sum|/max|sub-sum| = {abs(f) / max(big, 1e-300):.1e}')
    if kh2 > 0:
        check(f'(2) K{ip}: sub-sums nonzero; S00 + S10 = 0 and S01 + S11 = 0 separately',
              abs(S[0]) > 0.05 * sg and abs(S[0] + S[1]) < 0.03 * big and abs(S[2] + S[3]) < 0.03 * big,
              f'|S00|/max|seq| = {abs(S[0]) / sg:.2f}; |S00+S10|/max|S| = {abs(S[0] + S[1]) / big:.1e}, '
              f'|S01+S11|/max|S| = {abs(S[2] + S[3]) / big:.1e}')
    else:
        check(f'(2) K{ip}: kh = 0: transverse parts absent identically', max(abs(x) for x in S[1:]) == 0.0)
print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)
