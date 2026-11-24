"""
Independent check (python) of the two-loop reading-point blobs through O(e) used in item 2
(ndr_order_e.wl uses the Track M Mathematica generator: symbolic d-dim traces with the tr5 formula,
frame + O(N) Weingarten averages).  Here instead:
  * d-dimensional Clifford algebra represented as gammabar = g (x) 1, gammahat = g5 (x) Gamma_hat,
    reading gamma5 = g5 (x) 1; explicit 4x4 traces times hat-space traces (pairings);
  * momentum routing, frame, hat averages (Wishart system) and two-loop integrals of
    calc/trackM2/twoloop.py (u = 0 copy) and engine.F2.
Odd part with gamma5 at slot s of the string V4 S4 V3 S3 ... V0 S0 (twoloop.py order):
(1/2)(-1)^(s-1) tr[...]; vertices gamma^mu (no P_R; all P_R anticommuted to the slot).
"""
import os
import sys
import time
import itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import load_twoloop_u0, vadd, vscale, vdump, vload, FLD
import sympy as sp
from bm import GAM, GAMLOW, G5, slash, levi_low
from engine import series_of

tl = load_twoloop_u0()
NH = tl.NH
KBAR = tl.KBAR
I4 = sp.eye(4)


def hdot(t1, t2):
    def vec(t):
        if t[0] == 'v':
            return {t[1]: 1}
        return {1: 1, 2: -1}          # 'r' = l1 - l2
    a, b = vec(t1), vec(t2)
    out = tl.RR.zero
    for i, ci in a.items():
        for j, cj in b.items():
            out += ci*cj*tl.lhh(i, j)
    return out


def matchings(idx):
    if not idx:
        yield [], 1
        return
    f = idx[0]
    for j in range(1, len(idx)):
        rest = idx[1:j] + idx[j + 1:]
        for m, s in matchings(rest):
            yield [(f, idx[j])] + m, s*(-1)**(j - 1)


def hat_trace(tokens):
    n = len(tokens)
    if n % 2:
        return tl.RR.zero
    tot = tl.RR.zero
    for m, sgn in matchings(list(range(n))):
        fac = tl.RR.one*sgn
        ipart = []
        for (a, b) in m:
            ta, tb = tokens[a], tokens[b]
            if ta[0] == 'i' and tb[0] == 'i':
                fac = fac*NH
            elif ta[0] == 'i':
                ipart.append(tb)
            elif tb[0] == 'i':
                ipart.append(ta)
            else:
                fac = fac*hdot(ta, tb)
        if len(ipart) == 2:
            fac = fac*hdot(ipart[0], ipart[1])
        tot += fac
    return tot


def slots_for(presc, sv):
    """sv: vertex names in string order.  Returns list of (weight, slot)."""
    pos = {v: i for i, v in enumerate(sv)}
    n = len(sv)

    def after(v):
        return 2*pos[v] + 1

    def before(v):
        return 2*pos[v] if pos[v] > 0 else 2*n
    if presc.startswith("sym"):
        v = {"sym3": "E3", "sym1": "E1"}[presc]
        return [(sp.Rational(1, 2), after(v)), (sp.Rational(1, 2), before(v))]
    if presc.startswith("out"):
        v = {"out3": "E3", "out1": "E1", "out2": "E2"}[presc]
        p = pos[v]
        nxt, prv = sv[(p + 1) % n], sv[(p - 1) % n]
        if sorted([nxt, prv]) == ["Pa", "Pb"]:
            return [(sp.Rational(1, 2), after(nxt)), (sp.Rational(1, 2), before(prv))]
        return [(sp.Rational(1, 2), after(v)), (sp.Rational(1, 2), before(v))]
    raise ValueError(presc)


def _one(args):
    order, part, prescs = args
    ls = tl.lines_of(order)
    legpos = {v: i for i, v in enumerate(order)}
    sv = [order[i] for i in (4, 3, 2, 1, 0)]
    rbar = [tl.L1[m] - tl.L2v[m] for m in range(4)]
    acc = {p: sp.Integer(0) for p in prescs}
    accR = {p: tl.RR.zero for p in prescs}
    photon_opts = (['b', 'h'] if part == "F" else [(0, 0), (0, 1), (1, 0), (1, 1)])
    for hl in itertools.product([0, 1], repeat=5):
        for ph in photon_opts:
            nh = sum(hl) + (0 if part == "F" and ph == 'b' else (2 if part == "F" else sum(ph)))
            if nh % 2:
                continue
            # hat tokens in string order
            tokens = []
            for i in (4, 3, 2, 1, 0):
                v = order[i]
                if v in ("Pa", "Pb"):
                    if part == "F" and ph == 'h':
                        tokens.append(('i',))
                    if part == "G" and ph[0 if v == "Pa" else 1]:
                        tokens.append(('r',))
                if hl[i]:
                    tokens.append(('v', ls[i][0]))
            ht = hat_trace(tokens)
            if ht == 0:
                continue
            frame = {p: sp.Integer(0) for p in prescs}
            for mus in itertools.permutations([1, 2, 3]):
                lc = levi_low(mus[0], mus[1], mus[2], 0)*tl.kaps
                alphas = range(4) if (part == "F" and ph == 'b') else [None]
                for al in alphas:
                    V = [None]*5
                    V[legpos["E1"]] = GAM[mus[0]]
                    V[legpos["E2"]] = GAM[mus[1]]
                    V[legpos["E3"]] = GAM[mus[2]]
                    for nm, k in (("Pa", 0), ("Pb", 1)):
                        if part == "F":
                            V[legpos[nm]] = (GAM[al] if nm == "Pa" else GAMLOW[al]) if ph == 'b' else G5
                        else:
                            V[legpos[nm]] = G5 if ph[k] else slash(rbar)
                    S = [G5 if hl[i] else slash(tl.linevec(*ls[i])) for i in range(5)]
                    els = []
                    for i in (4, 3, 2, 1, 0):
                        els += [V[i], S[i]]
                    pre = [I4]
                    for x in els:
                        pre.append(pre[-1]*x)
                    suf = [I4]
                    for x in reversed(els):
                        suf.append(x*suf[-1])
                    suf = suf[::-1]          # suf[k] = els[k] ... els[9]
                    for p in prescs:
                        for (w, s) in slots_for(p, sv):
                            ss = s if s < 10 else 0
                            M = G5*suf[ss]*pre[ss]
                            sign = (-1)**(s - 1)
                            frame[p] += sp.Rational(1, 2)*sign*w*lc*M.trace()
            for p in prescs:
                fp = sp.expand(-sp.I*frame[p])
                if fp != 0:
                    accR[p] += tl.RQ_to_RR(tl.frame_to_RQ(fp))*ht
    idx = list(tl.denom_index(order, part))
    out = {}
    for p in prescs:
        rd = tl.to_D(tl.moments(accR[p]))
        out[p] = vdump(vscale(tl.integrate(rd, idx), 1/(6*tl.KB2)))
    return part, out


def compute(prescs, parts=("F", "G"), nproc=8):
    import multiprocessing as mpc
    jobs = [(o, p, prescs) for o in tl.orderings() for p in parts]
    with mpc.get_context("fork").Pool(nproc) as pool:
        res = pool.map(_one, jobs, chunksize=1)
    tot = {}
    for part, out in res:
        for p, v in out.items():
            tot[(p, part)] = vadd(tot.get((p, part), {}), vload(v))
    return tot


if __name__ == "__main__":
    t0 = time.time()
    prescs = ["sym3", "sym1", "out3", "out1", "out2"]
    tot = compute(prescs)
    es = sp.Symbol('e')
    print("two-loop reading-point blob, M2 units, u = 0, -k^2 = 1 (python, independent of ndr_order_e.wl):")
    for p in prescs:
        for part in ("F", "G"):
            print("  %-5s %s: %s" % (p, part, sp.expand(series_of(tot[(p, part)], 1))))
    print("compare ndr_order_e.out: sym3 F 16 + e(100-48z3); sym1 0; out3 F 4 + e(42-48z3), G 4e;"
          " out1,out2 F -2 + e(-29/3+8z3), G -2e")
    print("time %.0fs" % (time.time() - t0))
