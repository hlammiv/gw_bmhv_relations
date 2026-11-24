"""Track J5n driver: two-point-type functions of the chiral gauge theory through three loops in the S2^2 colours,
built from one- and two-loop graphs (gen.py, = calc/trackL9/gen.py + dressing) with gluon lines dressed by the
renormalization-free one-loop fermion bubble ('b', Forcer insertion ex) and BM's one-loop S2 GG counterterm ('s').

Functions (external momentum four-dimensional, phat = 0):
  GG   gluon two-point  eg(p) eg2(-p)        projections Pgb (gbar.X), Pbb (pbar.X.pbar)   [X = i Pi]
  G    ghost two-point  co(p) ci(p)          projection  P1 = i X (ratio to the tree i p^2 at p^2 = -1)
  CGC  cbar(p) G(0) c(p)                     projection  Pb = p.X (f^{XYZ} stripped)
Classes of three-loop configurations (see derivation/trackH/trackJ5_nonabelian.tex, Sec. 2):
  A  one-loop pure-gauge graphs, two insertions from {b, s} on gluon lines (all ordered assignments)
  B  one-loop pure-gauge graphs, one 3-gluon vertex -> BM's S2 cubic counterterm '3s', one insertion
  C  one-loop pure-gauge graphs, two 3-gluon vertices -> '3s'
  D  two-loop 'skeleton' graphs with one closed fermion loop that is not a two-point insertion, one insertion
  E  two-loop skeleton graphs with one 3-gluon vertex -> '3s'
  G  the one-loop fermion bubble with one two-loop fermion counterterm (kinetic 'Fk' or vertex 'Fv', CTOVER)
  (F, the graph with two fermion triangles, is computed by ftri.py.)
Lower orders (for the RG analysis): 'L1' one-loop (pure gauge 'P' and fermion bubble), 'L2' = calc/trackL8-type
two-loop S2 set (cls Q two-loop graphs + one-loop graphs with one one-loop counterterm) and 'L2P' = dressed one-loop
pure-gauge graphs (validation of the dressing against the explicit bubble graphs of L2).
Results: res3_<func><scheme>_<class>.pkl = list of (label, order, {proj: sympy expr}) with expr the raw projection
(poles kept, L = ln(-p^2/mu^2) restored by the (p^2)^{-n ep} scaling, n = loops + number of bubbles)."""
import sys, os, pickle, time, itertools, copy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import gen
from gen import P, vneg

ep, xi, Ls, C2, CA, S2, epi, cC2, cCA, cS2, lam = sp.symbols('ep xi L C2 CA S2 epi cC2 cCA cS2 lam')
CHUNK = int(os.environ.get('J5N_CHUNK', '4'))
HERE = gen.HERE


def extmom(func):
    if func == 'GG':
        return ['eg', 'eg2'], {'eg': P, 'eg2': vneg(P)}
    if func == 'G':
        return ['co', 'ci'], {'co': P, 'ci': P}
    if func == 'CGC':
        return ['co', 'eg', 'ci'], {'co': P, 'eg': {}, 'ci': P}
    raise ValueError(func)


PROJS = {'GG': ['PT'], 'G': ['P1'], 'CGC': ['Pb']}


def projstr(func, pn, scheme):
    if func == 'GG' and pn == 'PT':     # transverse coefficient a1 = T (times i): (gbar.X + pbar.X.pbar)/3 (BMHV), /(d-1) NDR
        f = '(1/3)' if scheme == 'B' else 'rat(1,3-2*ep)'
        return '%s*(%s+%s)' % (f, gen.projector('GG', 'Pgb', scheme), gen.projector('GG', 'Pbb', scheme))
    if func == 'G':
        return '(i_)'
    return gen.projector(func, pn, scheme)


def laurent(x, nmax):
    x = sp.expand(x)
    return sp.Add(*[t for t in sp.Add.make_args(x) if t.as_coeff_exponent(ep)[1] <= nmax])


def colour_expr(cf, basis):
    tot = 0
    for (re_, im_), b in zip(cf, basis):
        tot += (sp.Rational(re_.numerator, re_.denominator) + sp.I * sp.Rational(im_.numerator, im_.denominator)) \
            * sp.sympify(b.replace('^', '**'), locals={'C2': C2, 'CA': CA, 'S2': S2})
    return tot


def graphs(func, loops, nct, cls):
    ext, em = extmom(func)
    out = []
    for c in gen.contents(ext, loops, nct, cls):
        out += gen.enumerate_graphs(ext, c, loops, cls)
    return out, em


def gluon_internal(G):
    return [i for i, e in enumerate(G.edges) if e['kind'] == 'g' and e['a'][0] not in G.extern
            and e['b'][0] not in G.extern]


def is_insertion(G):
    """two-loop graph whose closed fermion loop is a two-point insertion on a gluon line (2 vertices, no external leg)"""
    lp = gen.fermion_loops(G)
    if len(lp) != 1 or len(lp[0]) != 2:
        return False
    for n in lp[0]:
        e = [x for x in G.edges if x['kind'] == 'g' and n in (x['a'][0], x['b'][0])][0]
        if e['a'][0] in G.extern or e['b'][0] in G.extern:
            return False
    return True


def assignments(edges, n, types=('b', 's')):
    """all maps edge -> ordered tuple of insertion types with total length n"""
    out = []
    for split in itertools.product(range(n + 1), repeat=len(edges)):
        if sum(split) != n:
            continue
        per = [list(itertools.product(types, repeat=k)) for k in split]
        for combo in itertools.product(*per):
            out.append({e: tuple(c) for e, c in zip(edges, combo) if c})
    return out


def variant(G, dress=None, ct3s=()):
    H = copy.copy(G)
    H.dress = dict(dress or {})
    H.ct3s = set(ct3s)
    return H


def three_nodes(G):
    return [n for n, t in G.ntype.items() if t == '3']


def configs(func, cl):
    """list of (Graph variant, order) for class cl"""
    out = []
    if cl in ('A', 'B', 'C', 'L2P'):
        gs, _ = graphs(func, 1, 0, 'P')
        for G in gs:
            ge = gluon_internal(G)
            if cl == 'A':
                for a in assignments(ge, 2):
                    out.append((variant(G, a), 3))
            elif cl == 'L2P':
                for a in assignments(ge, 1):
                    out.append((variant(G, a), 2))
            elif cl == 'B':
                for v in three_nodes(G):
                    for a in assignments(ge, 1):
                        out.append((variant(G, a, [v]), 3))
            elif cl == 'C':
                tn = three_nodes(G)
                if len(tn) >= 2:
                    for vs in itertools.combinations(tn, 2):
                        out.append((variant(G, {}, vs), 3))
    elif cl in ('D', 'E', 'L2S'):
        gs, _ = graphs(func, 2, 0, 'Q')
        for G in gs:
            if is_insertion(G):
                continue
            if cl == 'L2S':
                out.append((variant(G), 2))
            elif cl == 'D':
                for a in assignments(gluon_internal(G), 1):
                    out.append((variant(G, a), 3))
            else:
                for v in three_nodes(G):
                    out.append((variant(G, {}, [v]), 3))
    elif cl == 'G':
        gs, _ = graphs(func, 1, 1, 'Q')
        for G in gs:
            if any(t in ('Fk', 'Fv') for t in G.ntype.values()):
                out.append((variant(G), 3))
    elif cl == 'L1':
        for cls in ('P', 'Q'):
            gs, _ = graphs(func, 1, 0, cls)
            out += [(variant(G), 1) for G in gs]
    elif cl == 'L2':
        for lo, nct in ((2, 0), (1, 1)):
            gs, _ = graphs(func, lo, nct, 'Q')
            out += [(variant(G), 2) for G in gs]
    else:
        raise ValueError(cl)
    return out


def nbub(G):
    return sum(seq.count('b') for seq in getattr(G, 'dress', {}).values())


def evaluate(func, scheme, cl, tagbase, only=None):
    cf = configs(func, cl)
    _, em = extmom(func)
    built = []
    for k, (G, order) in enumerate(cf):
        if only is not None and k not in only:
            continue
        built.append((k, gen.build(G, scheme, em, func), order, nbub(G)))
    projs = PROJS[func]
    exprs = []
    for k, b, order, nb in built:
        for ti, (cfc, lor) in enumerate(b.terms):
            if all(c == (0, 0) for c in cfc):
                continue
            for pn in projs:
                exprs.append(('d%dt%d%s' % (k, ti, pn), '%s*%s*%s*%s' % (projstr(func, pn, scheme), b.line, b.pref, lor)))
    res = {}
    nlof = {k: b.nloops for k, b, _, _ in built}
    groups = {}
    for e in exprs:
        groups.setdefault(nlof[int(e[0][1:].split('t')[0])], []).append(e)
    chunks = [(nl, g[c0:c0 + CHUNK]) for nl, g in sorted(groups.items()) for c0 in range(0, len(g), CHUNK)]
    for nl, sub in chunks:
        tag = '%s_%s' % (tagbase, sub[0][0])
        cache = os.path.join(gen.FW, tag + '.res')
        prog = gen.form_program(sub, scheme, nl, tag + '.res')
        old = os.path.join(gen.FW, tag + '.frm')
        if os.path.exists(cache + '.ok') and os.path.exists(old) and open(old).read() == prog:
            txt = open(cache).read()
        else:
            t0 = time.time()
            txt = gen.run_form(prog, tag)
            open(cache + '.ok', 'w').write('ok')
            print('   FORM %s %.1fs' % (tag, time.time() - t0), flush=True)
        res.update(gen.parse(txt))
    out = []
    for k, b, order, nb in built:
        val = {pn: sp.Integer(0) for pn in projs}
        for ti, (cfc, lor) in enumerate(b.terms):
            if all(c == (0, 0) for c in cfc):
                continue
            ce = colour_expr(cfc, b.basis)
            for pn in projs:
                val[pn] += ce * res['d%dt%d%s' % (k, ti, pn)]
        nsc = b.nloops + nb
        for pn in projs:
            v = sp.expand(val[pn].subs(epi, 1 / ep))
            v = laurent(v, 0)
            v = sp.expand(sum(laurent(v, -n) * (-nsc * ep * Ls) ** n / sp.factorial(n) for n in range(0, 5)))
            v = laurent(v, 0)
            val[pn] = sp.expand(v.subs({cC2: C2, cCA: CA, cS2: S2}))
        lab = gen.describe(b.G, b.mom) + ' dress=%s ct3s=%s' % (getattr(b.G, 'dress', {}), sorted(getattr(b.G, 'ct3s', ())))
        out.append((lab, order, val))
    return out


# two-loop fermion counterterms on the one-loop bubble (class G), units a^2 (colour symbols cC2 cS2, cCA cS2):
#   singular = minus the two-loop poles of calc/trackL7/poles.out (BMHV; psibar psi C2 S2, psibar G psi (A) C2 S2, CA S2)
#   and NDR (calc/trackL7/S1NS.out, V1NS.out), finite: kinetic -K (E11, KS/L convention: n_V = 0).
def set_two_loop_fermion_cts():
    kfin = '+(471*xi^2-92*xi+1221)/43200' if os.environ.get('L7_SW') else '-(16779+92*xi-471*xi^2)/43200'
    bm_k = ('(cC2*cS2*(-(93*xi^2-16*xi-157)/720*epi' + kfin + ')'
            '+cCA*cS2*(-(519*xi^2+712*xi-16231)/86400))')
    bm_v = ('(cC2*cS2*(-(24*xi^2-3*xi-1)/180*epi)'
            '+cCA*cS2*(-(1/4)*epi^2-(33*xi^2-241*xi-1072)/1440*epi))')
    nd_k = NDR_CT['k']
    nd_v = NDR_CT['v']
    gen.CTOVER['Fk'] = (nd_k, bm_k)
    gen.CTOVER['Fv'] = (nd_v, bm_v)


# NDR: minus the two-loop poles of calc/trackL7/res_S1NS.pkl (psibar psi: -C2 S2/(2ep)) and res_V1NS.pkl
# (psibar G psi A: -C2 S2/(2ep) + CA S2 (1/(4ep^2) - 5/(24ep)))
NDR_CT = {'k': '(cC2*cS2*(1/2)*epi)', 'v': '(cC2*cS2*(1/2)*epi+cCA*cS2*(-(1/4)*epi^2+(5/24)*epi))'}


def main():
    func, scheme, cl = sys.argv[1], sys.argv[2], sys.argv[3]
    only = None
    if len(sys.argv) > 4:
        lo, hi = map(int, sys.argv[4].split(':'))
        only = set(range(lo, hi))
    gen.LAMORD = 0
    gen.EPMAX = int(os.environ.get('J5N_EPMAX', '3'))
    gen.MSBAR = int(os.environ.get('J5N_MSBAR', '5'))
    if cl == 'G':
        set_two_loop_fermion_cts()
    tb = '%s%s_%s' % (func, scheme, cl) + ('_m%d' % gen.MSBAR if os.environ.get('J5N_MSBAR') else '')
    if os.environ.get('L7_SW'):        # Papers I/II (SW) one-loop GG finite term and kinetic finite counterterm
        tb += '_sw'
    if only is not None:
        tb += '_%s' % sys.argv[4].replace(':', '-')
    t0 = time.time()
    out = evaluate(func, scheme, cl, tb, only)
    pickle.dump(out, open(os.path.join(HERE, 'res3_%s.pkl' % tb), 'wb'))
    for lab, order, v in out:
        print('[%d] %s' % (order, lab))
    print('configs %d, total %.0fs' % (len(out), time.time() - t0))


if __name__ == '__main__':
    main()
