"""v1: the Khat = 0 odd BOX with bulk legs (khat_i != 0, sum khat_i = 0) -- omega and khat dependence of its Ward-identity
DEFECT (J1 item; analogue of the F10 (b) triangle result D_j = C eps k k).

Colour-ordered abelian box, cyclic order 1..4, legs j = 1..4.  For each leg j:
    Delta_j = k_j . A + khat_j . U_j - contact_j,      contact_j = -i [ A_3(j+1, j+2, j+3 (+) j) - A_3(j (+) j+1, j+2, j+3) ]
(F10 eq. wi).  At Khat != 0 Delta_j = 0 exactly.  At Khat = 0 every amplitude (box, transversely polarized box, contact
triangles, which are Khat = 0 triangles with bulk legs) is defined by the proper-time order (x before T); the box is
UV-finite (C4 = 0, F6), the contact triangles are the F10 (b) triangles.  At khat = 0, Delta_j is the 4D proper-time
defect of F6 ('Locality'): (1/48 pi^2) eps^{nu rho sigma alpha} k_{j alpha} (sign set by the orientation).
Claim tested:  Delta_j(omega, khat) = Delta_j(khat = 0) on every leg, for every omega and khat configuration, while
k_j.A and khat_j.U_j separately depend on both.  Also: legs contracted with a transversely polarized other leg (the
4D limit has no such amplitude): defect expected 0.

Usage: python3 v1_box_k0.py PART [order ...]   PART = A (Z1, Z2), B (Z3) or C (Z4, three points); default orders 6 8.
Times (one thread): A 25 min at orders 6 8 10; B 45 min at 6 8 10; C 30 min at 6 8.
"""
import os, sys, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import numpy as np
from tf11_common import tc, amp, box_r, check, finish, fit3

part = sys.argv[1] if len(sys.argv) > 1 else 'A'
orders = [int(x) for x in sys.argv[2:]] or [6, 8]
tc.TSUB = 4           # log-T step 0.2: identical to step 0.1 to 1e-15 for this defect (probe, see note)
N_ = None
kb = np.array([[0.3, -0.5, 0.2, 0.7], [-0.4, 0.1, 0.6, -0.2], [0.25, 0.35, -0.45, 0.1]]); kb = np.vstack([kb, -kb.sum(0)])
r0 = box_r(kb)


def rolled(r, kh, pol, j):
    sh = j - 1
    return np.roll(r, -sh, axis=0), np.roll(kh, -sh, axis=0), list(pol[sh:] + pol[:sh])


def contact(r, kh, w, pol):
    """contact terms of leg 1 (frame already rotated so that the contracted leg is first)."""
    ptri = list(pol[1:])
    khA = np.vstack([kh[1:-1], kh[-1] + kh[0]]); rA = np.vstack([r[1:-1], r[0]])
    khB = np.vstack([kh[0] + kh[1], kh[2:]]); rB = r[1:]
    return -1j * (amp(rA, khA, w, pol=ptri) - amp(rB, khB, w, pol=ptri))


def defects_4d(kh, w, order):
    """all four legs, all other legs 4D-polarized.  Returns list of (Delta_j, k.A, khat.U, contact) in the rotated
    frame of leg j (indices: legs j+1, j+2, j+3), and the box A."""
    A = amp(r0, kh, w, order=order)
    out = []
    for j in range(1, 5):
        r, khr, _ = rolled(r0, kh, [N_] * 4, j)
        Ar = np.transpose(A, list(np.roll(np.arange(4), -(j - 1))))      # cyclicity of the colour-ordered box
        k1 = r[-1] - r[0]
        kA = np.tensordot(k1, Ar, axes=(0, 0))
        kU = np.zeros_like(kA)
        for a in range(khr.shape[1]):
            if khr[0, a] != 0:
                kU = kU + khr[0, a] * amp(r, khr, w, pol=[a, N_, N_, N_], order=order)
        ct = contact(r, khr, w, [N_] * 4)
        out.append((kA + kU - ct, kA, kU, ct))
    return out, A


def defect_pol(kh, w, j, pol, order):
    r, khr, polr = rolled(r0, kh, pol, j)
    p = list(polr); p[0] = None
    A = amp(r, khr, w, pol=p, order=order)
    kA = np.tensordot(r[-1] - r[0], A, axes=(0, 0))
    kU = 0.0
    for a in range(khr.shape[1]):
        if khr[0, a] != 0:
            p[0] = a
            kU = kU + khr[0, a] * amp(r, khr, w, pol=p, order=order)
    ct = contact(r, khr, w, polr)
    return kA + kU - ct, kA, kU, ct


# ------------------------------------------------------------------ reference: khat = 0 (4D proper-time defect)
ref = {}
for o in orders:
    t0 = time.time()
    # cyclicity check of the transpose used above (once)
    if o == orders[0]:
        A = amp(r0, np.zeros((4, 1)), 1.0, order=o)
        r2, _, _ = rolled(r0, np.zeros((4, 1)), [N_] * 4, 2)
        A2 = amp(r2, np.zeros((4, 1)), 1.0, order=o)
        dcyc = np.abs(A2 - np.transpose(A, [1, 2, 3, 0])).max() / np.abs(A).max()
        check('cyclicity of the colour-ordered box (rotated frame = transposed tensor)', dcyc < 1e-12, f'{dcyc:.1e}')
    D0, A0 = defects_4d(np.zeros((4, 1)), 1.0, o)
    ref[o] = (D0, A0)
    cs = [fit3(D0[j][0], [kb[j], kb[(j + 1) % 4], kb[(j + 2) % 4]]) for j in range(4)]
    cs = [(c * 48 * np.pi**2, res) for c, res in cs]
    print(f'order {o}: 4D defect Delta_j = c1 eps k_j + c2 eps k_(j+1) + c3 eps k_(j+2), (48 pi^2)(c1, c2, c3) on legs 1..4:  '
          + '; '.join(f'({c[0].real:+.6f}, {c[1].real:+.1e}, {c[2].real:+.1e}) res {res:.0e}' for c, res in cs)
          + f'   [{time.time()-t0:.0f}s]', flush=True)
csl = [c for c, _ in cs]
check('4D proper-time defect = +-(1/48 pi^2) eps k_j on every leg (F6 Locality)',
      all(abs(abs(c[0]) - 1) < 1e-4 and abs(c[1]) < 1e-4 and abs(c[2]) < 1e-4 for c in csl),
      'signs ' + str([int(np.sign(c[0].real)) for c in csl]))

# ------------------------------------------------------------------ Khat = 0 with bulk legs
if part == 'A':
    configs = [('Z1 two adjacent bulk legs (1,2): (q, -q, 0, 0)', lambda q: np.array([[q], [-q], [0.0], [0.0]])),
               ('Z2 two opposite bulk legs (1,3): (q, 0, -q, 0)', lambda q: np.array([[q], [0.0], [-q], [0.0]]))]
    polcases = [('Z1', 3, [0, N_, N_, N_], 'leg 3 contracted, leg 1 transverse'),
                ('Z1', 4, [0, N_, N_, N_], 'leg 4 contracted, leg 1 transverse'),
                ('Z2', 2, [0, N_, N_, N_], 'leg 2 contracted, leg 1 transverse')]
elif part == 'B':
    configs = [('Z3 three bulk legs (1,2,4), planar', lambda q: q * np.array([[1.0, 0.2], [-0.3, 0.9], [0.0, 0.0], [-0.7, -1.1]]))]
    polcases = [('Z3', 3, [0, N_, N_, N_], 'leg 3 (4D) contracted, leg 1 transverse dir 0'),
                ('Z3', 2, [1, N_, N_, N_], 'leg 2 (bulk) contracted, leg 1 transverse dir 1')]
else:
    configs = [('Z4 four bulk legs, three directions', lambda q: q * np.array([[0.5, 0.2, -0.3], [-0.2, 0.6, 0.1],
                                                                           [0.3, -0.1, 0.4], [-0.6, -0.7, -0.2]]))]
    polcases = [('Z4', 1, [N_, 2, N_, N_], 'leg 1 (bulk) contracted, leg 2 transverse dir 2')]
points = [(1.0, 1.0), (0.5, 1.0), (2.0, 1.0), (1.0, 0.4), (1.0, 2.0)] if part != 'C' else [(1.0, 1.0), (0.5, 1.0), (2.0, 1.0)]
if os.environ.get('F11_ONLY'):          # restrict to one (omega, q) point, e.g. F11_ONLY=1.0,2.0 (higher-order rerun)
    points = [tuple(float(x) for x in os.environ['F11_ONLY'].split(','))]
print('\nrows: dev_j = |Delta_j - Delta_j(4D)| / |Delta_j(4D)| per leg (orders ' + ', '.join(map(str, orders)) + ');'
      '  |k.A - k.A(4D)|, |khat.U| in units of |Delta(4D)|;  |A - A_4D|/|A_4D|')
for name, mk in configs:
    print('\n' + name)
    worst = {o: 0.0 for o in orders}; worst_res = 0.0; mixmax = 0.0
    for (w, q) in points:
        kh = mk(q)
        line = f'  w = {w:3.1f}, q = {q:3.1f}: '
        for o in orders:
            t0 = time.time()
            Ds, A = defects_4d(kh, w, o)
            D0, A0 = ref[o]
            devs = [np.abs(Ds[j][0] - D0[j][0]).max() / np.abs(D0[j][0]).max() for j in range(4)]
            worst[o] = max(worst[o], max(devs))
            line += f'[o{o}] dev = ' + ', '.join(f'{d:.1e}' for d in devs)
            if o == orders[-1]:
                sz = np.abs(D0[0][0]).max()
                dA = max(np.abs(Ds[j][1] - D0[j][1]).max() for j in range(4)) / sz
                kU = max(np.abs(Ds[j][2]).max() for j in range(4)) / sz
                mixmax = max(mixmax, dA)
                line += f';  |dk.A| = {dA:.3f}, |khat.U| = {kU:.3f};  |A - A4D|/|A4D| = {np.abs(A - A0).max()/np.abs(A0).max():.3f}'
            line += f' [{time.time()-t0:.0f}s]  '
        print(line, flush=True)
    o = orders[-1]
    # quadrature-limited: require the highest order below 1e-4 and a fall by >= 3 per order step
    ok = worst[o] < 1e-4 and all(worst[b] < worst[a] / 3 for a, b in zip(orders[:-1], orders[1:]))
    check(f'{name[:2]}: Delta_j = Delta_j(4D) on all legs, all omega, q (falls with order)', ok and mixmax > 1e-2,
          ', '.join(f'order {oo}: max dev {worst[oo]:.1e}' for oo in orders) + f';  max |dk.A|/|Delta| = {mixmax:.2f}')

print('\ntransversely polarized other legs (no 4D counterpart): defect in units of |Delta(4D)|')
for cname, j, pol, what in polcases:
    kh = dict((c[0][:2], c[1]) for c in configs)[cname](1.0)
    vals = []
    for o in orders:
        t0 = time.time()
        D, kA, kU, ct = defect_pol(kh, 1.0, j, pol, o)
        sz = np.abs(ref[o][0][0][0]).max()
        vals.append((np.abs(D).max() / sz, np.abs(kA).max() / sz, np.abs(np.asarray(kU)).max() / sz, np.abs(ct).max() / sz, time.time() - t0))
    print(f'  {cname} {what}: ' + '; '.join(f'o{o}: |Delta| = {v[0]:.1e} (|k.A| {v[1]:.3f}, |khat.U| {v[2]:.3f}, |contact| {v[3]:.3f}) [{v[4]:.0f}s]'
                                         for o, v in zip(orders, vals)), flush=True)
    check(f'{cname} {what}: defect vanishes (falls with order)', vals[-1][0] < 1e-4 and (len(vals) == 1 or vals[-1][0] < vals[0][0]),
          ', '.join(f'o{o}: {v[0]:.1e}' for o, v in zip(orders, vals)))
finish()
