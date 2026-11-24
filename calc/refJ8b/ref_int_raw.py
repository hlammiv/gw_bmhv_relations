"""refJ8b driver (RAW variant: no subtraction, direct integral; only for Re n < 0): one (graph, type) two-loop number with the rho-subtraction of ref_lib.

usage: python3 -I ref_int.py OUT.json z n_re mode Nu Nr Ns [graphs] [typs] [w] [brane] [eps]
  mode 'cs': n = n_re + i h (h = 1e-30); at n_re = 0: pole = Re G0, finite = Re bulk - 2 Im G0 / h.
  mode 're': real n (needs Re n < 0 or the subtraction formula is used anyway: value = bulk - 2 G0 / n).
"""
import os as _o, sys as _s; _s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import json, sys, time, itertools
import numpy as np
import ref_lib as L

H = 1e-30

REG = {  # graph -> list of regions (Dset with photon first, Oset, constrained?)
    'SE1': [((4, 2), (0, 1, 3), False)],
    'SE2': [((4, 1), (0, 2, 3), False)],
    'CR': [((4, 1, 2), (0, 3), True), ((4, 0, 3), (1, 2), True)],
}


def simplex(k, X, Xc):
    """k parts from k-1 coordinates X (list of arrays) with complements; returns parts list and jacobian."""
    if k == 2:
        return [X[0], Xc[0]], 1.0
    if k == 3:
        return [X[0], Xc[0] * X[1], Xc[0] * Xc[1]], Xc[0]
    raise ValueError


def region_integral(seq, typ, Dset, Oset, constr, pp, w, n, Nu, Nr, Ns, eps, table, chunk=40000):
    kD = len(Dset); kO = len(Oset)
    u, wu = L.es0inf(Nu, -3.3, 1.9)
    r, rc, wr = L.ts01(Nr, 3.3)         # rho in (0,1), RAW: deeper endpoint
    y, yc, wy = L.ts01(Nr)              # (1, L) piece
    sx, sxc, sw = L.ts01(Ns)
    # outer grid over (u, S_D coords, S_O coords)
    nd = (kD - 1) + (kO - 1)
    grids = [np.arange(Nu)] + [np.arange(Ns)] * nd
    idx = np.array(list(itertools.product(*grids))).T
    U = u[idx[0]]; WU = wu[idx[0]]
    XS = [sx[idx[1 + a]] for a in range(nd)]; XSc = [sxc[idx[1 + a]] for a in range(nd)]
    WS = np.prod([sw[idx[1 + a]] for a in range(nd)], axis=0) if nd else 1.0
    partsD, jD = simplex(kD, XS[:kD - 1], XSc[:kD - 1])
    partsO, jO = simplex(kO, XS[kD - 1:], XSc[kD - 1:])
    Wbase = WU * WS * jD * jO
    fD = partsD[0]; fDc = XSc[0]          # photon fraction in D (constrained: L = 1/(1 - fD)) and 1 - fD (stable)

    def I_of_rho(rho, sl):
        """integrand at given rho (array over outer points in slice sl), at fixed u."""
        P = [None] * 5
        for j, d in enumerate(Oset):
            P[d] = partsO[j][sl]
        for j, d in enumerate(Dset):
            P[d] = rho * partsD[j][sl]
        tmp = [np.asarray(x, float) for x in P]
        G = L.gauss_sym(seq)['f']
        Q1 = G['Qd'](*tmp) / G['det'](*tmp)
        tau = U[sl] / (pp * Q1)
        Pt = [x * tau for x in tmp]
        d = L.density(seq, typ, Pt[:4], Pt[4], pp, w, n, table)
        return d * tau ** 4 * rho ** (kD - 1) / (pp * Q1)

    ex = 1 + n / 2
    bulk = 0j; G0 = 0j
    Npts = U.shape[0]
    for c0 in range(0, Npts, chunk):
        sl = slice(c0, min(Npts, c0 + chunk))
        gs = [I_of_rho(eps * f, sl) * (eps * f) ** ex for f in (1, 2, 4)]
        g0 = 0.0 * gs[0]   # RAW: no subtraction
        G0 += np.sum(g0 * Wbase[sl])
        for rho, wrho in zip(r, wr):
            Iv = I_of_rho(rho, sl)
            bulk += np.sum((Iv - rho ** (-ex) * g0) * wrho * Wbase[sl])
        # (1, L): rho = 1/X, X = 1 - f y,  f = 1 - 1/L = photon fraction (constrained) or 1 (unconstrained)
        f = fD[sl] if constr else 1.0
        for yy, yyc, wyy in zip(y, yc, wy):
            X = fDc[sl] + f * yyc if constr else yyc + 0 * U[sl]
            rho = 1.0 / X
            Iv = I_of_rho(rho, sl)
            bulk += np.sum(Iv * f / X ** 2 * wyy * Wbase[sl])
    return bulk, G0


def main(argv):
    out, z, nre, mode, Nu, Nr, Ns = argv[1], float(argv[2]), float(argv[3]), argv[4], int(argv[5]), int(argv[6]), int(argv[7])
    graphs = argv[8].split(',') if len(argv) > 8 else ['SE1', 'CR']
    typs = argv[9].split(',') if len(argv) > 9 else ['EE', 'cc']
    w = float(argv[10]) if len(argv) > 10 else 1.0
    L.CFG['brane'] = len(argv) > 11 and argv[11] == 'brane'
    eps = float(argv[12]) if len(argv) > 12 else 1e-4
    n = nre + 1j * H if mode == 'cs' else nre
    res = dict(z=z, n=nre, mode=mode, Nu=Nu, Nr=Nr, Ns=Ns, w=w, brane=L.CFG['brane'], eps=eps, h=H, parts={})
    for g in graphs:
        for typ in typs:
            if L.CFG['brane'] and typ == 'cc':
                continue
            t0 = time.time()
            table = L.trace_table(g, typ)
            b = 0j; G0 = 0j
            for (D, O, c) in REG[g]:
                bb, gg = region_integral(g, typ, D, O, c, z * w, w, n, Nu, Nr, Ns, eps, table)
                b += bb; G0 += gg
            rec = {'bulk': [b.real, b.imag], 'G0': [G0.real, G0.imag], 'sec': time.time() - t0}
            if mode == 'cs' and nre == 0:
                rec['pole'] = G0.real; rec['finite'] = b.real - 2 * G0.imag / H
            else:
                v = b - 2 / n * G0
                rec['value'] = v.real
                if mode == 'cs':
                    rec['dvalue'] = v.imag / H
            res['parts'][f'{g}_{typ}'] = rec
            print(g, typ, rec, flush=True)
            json.dump(res, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv)
