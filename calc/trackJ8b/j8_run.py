"""Track J8b driver: one two-loop number per call, written as JSON.

usage: python3 -I j8_run.py OUT.json z n_re mode ny nT [seqs] [typs] [proj] [which] [w] [flat|bulkB] [raw_m] [tlo] [eps]
  eps: smallest y of the quadratic extrapolation of g(0) (default 1e-4; points eps, 2 eps, 4 eps)
  mode 'cs'  : complex step at n = n_re + i h (gives value and d/dn; at n_re = 0 the pole and finite parts)
  mode 're'  : real n = n_re
Output per (seq, typ): bulk and g0 (complex, as [re, im]) summed over the 120 Hepp sectors, plus timing.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import sys
import time
import numpy as np
import j8_sectors as S

H = 1e-30


def main(argv):
    out, z, nre, mode, ny, nT = argv[1], float(argv[2]), float(argv[3]), argv[4], int(argv[5]), int(argv[6])
    seqs = argv[7].split(',') if len(argv) > 7 else ['SE1', 'SE2', 'CR']
    typs = argv[8].split(',') if len(argv) > 8 else ['EE', 'cc']
    S.MODE['proj'] = argv[9] if len(argv) > 9 else 'P'
    S.MODE['which'] = int(argv[10]) if len(argv) > 10 else 1
    w = float(argv[11]) if len(argv) > 11 else 1.0
    S.C.FLAT['on'] = (len(argv) > 12 and argv[12] == 'flat')
    raw = int(argv[13]) if len(argv) > 13 else 0
    S.MODE['tlo'] = float(argv[14]) if len(argv) > 14 else 1e-7
    eps = float(argv[15]) if len(argv) > 15 else 1e-4
    n = nre + 1j * H if mode == 'cs' else nre
    res = {'z': z, 'n': nre, 'mode': mode, 'ny': ny, 'nT': nT, 'w': w, 'proj': S.MODE['proj'],
           'which': S.MODE['which'], 'h': H, 'flat': S.C.FLAT['on'], 'raw': raw, 'tlo': S.MODE['tlo'], 'eps': eps, 'parts': {}}
    t0 = time.time()
    for seq in seqs:
        for typ in typs:
            t1 = time.time()
            r = S.total(seq, typ, z * w, w, n, ny=ny, nT=nT, raw=raw, eps=eps)
            res['parts'][f'{seq}_{typ}'] = {'bulk': [r['bulk'].real, r['bulk'].imag],
                                            'g0': [r['g0'].real, r['g0'].imag], 'sec': time.time() - t1}
            json.dump(res, open(out, 'w'), indent=1)
    res['seconds'] = time.time() - t0
    json.dump(res, open(out, 'w'), indent=1)


def summarize(res):
    """For mode cs at n = 0: pole = sum Re g0 (must vanish); finite = sum [Re bulk - 2 Im g0 / h].
    For real n: value = sum [bulk - (2/n) g0]."""
    n, h = res['n'], res['h']
    out = {}
    for k, p in res['parts'].items():
        b = complex(*p['bulk']); g = complex(*p['g0'])
        if res['mode'] == 'cs' and n == 0:
            out[k] = {'pole_g0': g.real, 'finite': b.real - 2 * g.imag / h, 'bulk': b.real, 'dn_g0': g.imag / h}
        elif res['mode'] == 'cs':
            nn = n + 1j * h
            v = b - 2 / nn * g
            out[k] = {'value': v.real, 'dvalue_dn': v.imag / h}
        else:
            out[k] = {'value': (b - 2 / n * g).real}
    return out


if __name__ == '__main__':
    main(sys.argv)
