"""refL6 driver.  python3 -I run.py <func> <kin> <scheme>
func V (psibar G psi; kin 1 = psibar(p)G(0)psi(p), kin 2 = psibar(p)G(p)psi(0)), S (psibar psi), G (cbar c).
Writes res_<func><kin><scheme>.pkl = {'one': {proj: expr}, 'two': {proj: expr}, 'graphs': [...]}; expressions are
ratios to the tree in units a^n, Laurent in ep (one loop to ep^1, two loops to ep^0), L = ln(-p^2/mu^2);
'two' = two-loop graphs + one-loop graphs with one one-loop counterterm (no two-loop counterterm)."""
import sys, os, pickle, time
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import graphs as G
import build as B

ep, xi, L, C2, CA, epi, cC2, cCA = sp.symbols('ep xi L C2 CA epi cC2 cCA')
CHUNK = 10


def setup(func, kin):
    P = G.P
    if func == 'V':
        ext = ['Xpsi', 'Xpsibar', 'Xg']
        inj = {'Xpsi': P, 'Xg': 0, 'Xpsibar': -P} if kin == 1 else {'Xpsi': 0, 'Xg': P, 'Xpsibar': -P}
        return ext, inj, 'V', ['P1', 'P2']
    if func == 'S':
        return ['Xpsi', 'Xpsibar'], {'Xpsi': P, 'Xpsibar': -P}, 'S', ['P1']
    return ['Xc', 'Xcb'], {'Xc': P, 'Xcb': -P}, 'G', ['P1']


def trunc(x, nmax):
    x = sp.expand(x)
    return sp.Add(*[t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] <= nmax])


def evaluate(func, kin, scheme, loops, nct, tag):
    ext, inj, mode, projs = setup(func, kin)
    cache = os.path.join(HERE, 'graphs_%s_%d_%d.pkl' % (''.join(ext), loops, nct))
    if os.path.exists(cache):
        gl = pickle.load(open(cache, 'rb'))
    else:
        gl = []
        for c in G.contents(ext, loops, nct):
            gl += G.enumerate_graphs(ext, c)
        pickle.dump(gl, open(cache, 'wb'))
    amps, info = [], []
    for g in gl:
        A = B.amplitude(g, scheme, inj, mode)
        info.append((g.content, str(g.weight), [(e[0], e[1], e[2]) for e in g.edges], A.forcer is not None))
        if A.forcer is None or not A.terms:
            continue
        amps.append(A)
    print('%s: %d graphs, %d nonzero-candidates' % (tag, len(gl), len(amps)), flush=True)
    tot = {pn: 0 for pn in projs}
    per = []
    order = loops + nct
    nmax = 2 - order
    for c0 in range(0, len(amps), CHUNK):
        ch = amps[c0:c0 + CHUNK]
        items, names = [], []
        for ai, A in enumerate(ch):
            for pn in projs:
                items.append((A, mode, pn))
                names.append('X%d%s' % (ai, pn))
        prog = B.program(items, names, scheme, '%s_%d.res' % (tag, c0))
        t0 = time.time()
        res = B.parse(B.run(prog, '%s_%d' % (tag, c0)))
        print('  chunk %d (%.0fs)' % (c0, time.time() - t0), flush=True)
        for ai, A in enumerate(ch):
            v = {}
            for pn in projs:
                x = sp.expand(res['X%d%s' % (ai, pn)].subs({epi: 1 / ep, cC2: C2, cCA: CA}))
                x = trunc(x, nmax + 1)
                sc = sum((-A.loops * ep * L) ** n / sp.factorial(n) for n in range(5))
                x = trunc(sp.expand(x * sc), nmax)
                assert not x.has(sp.I), (tag, x)
                v[pn] = x
                tot[pn] += x
            per.append((A.g.content, str(A.g.weight), v))
    return {pn: sp.expand(x) for pn, x in tot.items()}, per, info


def AB(scheme, v, nmax):
    P1, P2 = v['P1'], v['P2']
    if scheme == 'B':
        return trunc((P1 - P2) / 3, nmax), trunc((4 * P2 - P1) / 3, nmax)
    inv = sp.series(1 / (3 - 2 * ep), ep, 0, 6).removeO()
    return trunc(sp.expand((P1 - P2) * inv), nmax), trunc(sp.expand(((4 - 2 * ep) * P2 - P1) * inv), nmax)


def main():
    func, kin, scheme = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    assert os.path.exists(os.path.join(B.FW, 'hat.h')), 'run mkhat.py first'
    tag = '%s%d%s' % (func, kin, scheme)
    out = {'graphs': {}}
    for (lp, nct, key) in ((1, 0, 'one'), (2, 0, 'l2'), (1, 1, 'ct')):
        tot, per, info = evaluate(func, kin, scheme, lp, nct, '%s_%s' % (tag, key))
        out[key] = tot
        out['graphs'][key] = (per, info)
    out['two'] = {k: sp.expand(out['l2'][k] + out['ct'][k]) for k in out['l2']}
    if func == 'V':
        for key, nmax in (('one', 1), ('two', 0)):
            A_, B_ = AB(scheme, out[key], nmax)
            out[key] = {'A': A_, 'B': B_}
    else:
        for key in ('one', 'two'):
            out[key] = {'S': out[key]['P1']}
    pickle.dump(out, open(os.path.join(HERE, 'res_%s.pkl' % tag), 'wb'))
    for key in ('one', 'two'):
        for k, x in out[key].items():
            print('TOTAL %s %s %s = %s' % (tag, key, k, sp.collect(sp.expand(x), [C2, CA, ep])))


if __name__ == '__main__':
    main()
