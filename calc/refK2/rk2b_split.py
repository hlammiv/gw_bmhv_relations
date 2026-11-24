"""Split the BJLW single-trace projection of the HV cross-line structure b (same order) into
(bar,bar), mixed (one hat per line), (hat,hat) pieces; VLL and VLR, D0 = 6, 8 (n = 2, 4)."""
import sys; sys.path.insert(0, '/home/hlamm/Desktop/Ideas/contin_gw/calc/refK2')
import numpy as np
from rk2_bjlw import setup, proj
for D0 in (6, 8):
    g, one, g5, chi = setup(D0)
    PL = (one - g5) / 2; PR = (one + g5) / 2
    for sec, (cA, cB) in (('VLL', (PL, PL)), ('VLR', (PL, PR))):
        if sec == 'VLL':
            P = lambda prs: sum(proj(prs, g[t] @ (one + g5), g[t] @ (one + g5)) for t in range(4))
        else:
            P = lambda prs: proj(prs, one - g5, one + g5)
        tree = P([(g[m] @ cA, g[m] @ cB) for m in range(4)])
        parts = {'barbar': [], 'mixed': [], 'hathat': []}
        for dg in ('b', 'c1'):
            parts = {'barbar': [], 'mixed': [], 'hathat': []}
            for m in range(4):
                A0, B0 = g[m] @ cA, g[m] @ cB
                for a in range(D0):
                    for b in range(D0):
                        h = (a >= 4) + (b >= 4)
                        key = ['barbar', 'mixed', 'hathat'][h]
                        if dg == 'b':
                            parts[key].append((g[a] @ g[b] @ A0, g[a] @ g[b] @ B0))
                        else:
                            parts[key].append((g[a] @ g[b] @ A0, B0 @ g[b] @ g[a]))
            print(D0 - 4, sec, dg, {k: round((P(v) / tree).real, 6) for k, v in parts.items()})
