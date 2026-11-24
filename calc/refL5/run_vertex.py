"""refL5: psibar G psi vertex, one loop (C2, CA) and the S2 parts of two loops (C2 S2, CA S2), both kinematics,
both schemes, on the independent FORM/Forcer builder gen.py.  Writes vertex_<kin>.pkl and prints the functions.
Usage: python3 -I run_vertex.py <kin>   (kin = 1: psibar(p) G(0) psi(p);  kin = 2: psibar(p) G(p) psi(0))"""
import sys, os, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import gen

kin = int(sys.argv[1])
ep, xi, L, z2, z3 = sp.symbols('ep xi L z2 z3')
PROJ = {'P1': '(1/4)*g_(1,mu)', 'P2': '(1/4)*(-1)*g_(1,p)*p(mu)'}
res = {}
for scheme in ('N', 'B'):
    for part in ('ab1', 'na1', 'abS2', 'naS2'):
        t0 = time.time()
        terms = gen.vertex_terms(scheme, kin, part)
        for nl in (1, 2):
            sel = [t for _, t in terms if t.loops == nl]
            if not sel:
                continue
            prog, names = gen.form_program({'X': sel}, scheme, PROJ, None, 'out.res')
            tag = 'v%d_%s_%s_%d' % (kin, scheme, part, nl)
            r = gen.parse(gen.run_form(prog.replace('out.res', tag + '.res'), tag))
            for pn in PROJ:
                res[(scheme, part, nl, pn)] = sp.expand(r['X' + pn])
        print(scheme, part, '%.1fs' % (time.time() - t0), flush=True)

def ser(x, n=0):
    return sp.expand(sp.series(x, ep, 0, n + 1).removeO())

def AB(scheme, P1, P2):
    if scheme == 'B':
        return (P1 - P2) / 3, (4 * P2 - P1) / 3
    d = 4 - 2 * ep
    return (P1 - P2) / (d - 1), (d * P2 - P1) / (d - 1)

out = {}
for scheme in ('N', 'B'):
    for part in ('ab1', 'na1', 'abS2', 'naS2'):
        A = 0; B = 0
        for nl in (1, 2):
            if (scheme, part, nl, 'P1') not in res:
                continue
            a, b = AB(scheme, res[(scheme, part, nl, 'P1')], res[(scheme, part, nl, 'P2')])
            sc = sp.exp(-nl * ep * L)
            A += a * sc; B += b * sc
        out[(scheme, part)] = (ser(A.subs('epi', 1 / ep).subs(sp.Symbol('epi'), 1 / ep)),
                               ser(B.subs(sp.Symbol('epi'), 1 / ep)))
col = {}
for scheme in ('N', 'B'):
    ab1, na1, abS, naS = (out[(scheme, k)] for k in ('ab1', 'na1', 'abS2', 'naS2'))
    col[(scheme, 'C2')] = ab1
    col[(scheme, 'CA')] = tuple(sp.expand(-x / 2 - sp.I / 2 * y) for x, y in zip(ab1, na1))
    col[(scheme, 'C2S2')] = abS
    col[(scheme, 'CAS2')] = tuple(sp.expand(-x / 2 - sp.I / 2 * y) for x, y in zip(abS, naS))
pickle.dump({'parts': out, 'col': col}, open('vertex_%d.pkl' % kin, 'wb'))
for k, v in col.items():
    print('kin%d %s %-5s A = %s' % (kin, k[0], k[1], sp.collect(v[0], ep)))
    print('kin%d %s %-5s B = %s' % (kin, k[0], k[1], sp.collect(v[1], ep)))
