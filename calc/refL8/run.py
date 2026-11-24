"""Referee refL8 driver: C2 S2 part of two-loop GG and GGG(p,-p,0), BMHV and NDR,
general xi.  Usage: python3 -I run.py  (writes results.pkl, run.out)."""
import os, sys, pickle, time
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen, colour
from gen import ep, xi, L, ctS, ctV, z3

ORDER = 1  # keep ep^-2..ep^ORDER in intermediate series


def ser(e, lo=-2, hi=0):
    e = sp.expand(e)
    return sp.expand(sum(sp.expand(e).coeff(ep, k) * ep ** k for k in range(lo, hi + 1)))


def cfrac(c):
    (ar, ai) = c
    s = f'({ar.numerator}/{ar.denominator})'
    if ai != 0:
        s = f'({s}+i_*({ai.numerator}/{ai.denominator}))'
    return s


# ------------------------------------------------------------ subgraphs
def subgraphs(scheme):
    kv = 'kb' if scheme == 'B' else 'k'
    S_ = f'(i_*(g_(1,Q)-g_(1,{kv}))*DEN(1))'
    glu = f'(-i_)*DEN(2)*(d_(al,be)-(1-xi)*{kv}(al)*{kv}(be)*DEN(2))'
    sig = f'(i_*g_(1,be))*{S_}*(i_*g_(1,al))*{glu}'
    lam = f'(i_*g_(1,be))*{S_}*(i_*g_(1,rho))*{S_}*(i_*g_(1,al))*{glu}'
    dg = lambda integ: dict(integrand=integ, vx='vx(-Q,p1,p2)*vx(-p1,-p2,Q)', k='p2', l=None,
                            loops=1, dens={1: 'p1', 2: 'p2'})
    exprs = [('X', '1/4', dg(sig), 'iQQ*g_(1,Q)'),
             ('P1', '1/2', dg(lam), 'g_(1,rho)'),
             ('P2', '1/2', dg(lam), 'Q(rho)*iQQ*g_(1,Q)')]
    name = f'sub_{scheme}'
    gen.form_program(name, exprs, scheme)
    r = gen.run_form(name)
    Dm = 4 if scheme == 'B' else 4 - 2 * ep
    A = sp.expand(sp.series((r['P1'] - r['P2']) / (2 * Dm - 2), ep, 0, 3).removeO())
    X = sp.expand(r['X'])
    return X, A


# ------------------------------------------------------------ diagram sets
def diagram_sets(proc):
    if proc == 'GG':
        ext = [('E', 'mu', 1), ('E', 'nu', -1)]
        extlab = {'mu': 0, 'nu': 1}
    else:
        ext = [('E', 'mu', 1), ('E', 'nu', -1), ('E', 'rho', 0)]
        extlab = {'mu': 0, 'nu': 1, 'rho': 2}
    sets = {}
    sets['one'] = gen.sequences(ext)
    sets['two'] = gen.sequences(ext + [('I',), ('I',)])
    sets['ctS'] = gen.sequences(ext + [('S',)])
    cv = []
    for i in range(len(ext)):
        e2 = list(ext); e2[i] = ('EV',) + ext[i][1:]
        cv += gen.sequences(e2)
    sets['ctV'] = cv
    return sets, extlab


def colour_coef(kind, seq, extlab):
    if kind == 'one':
        vals = [colour.colour_value(seq, R, extlab) / R['S2'] for R in colour.REPS]
        v = vals[0]
        assert max(abs(x - v) for x in vals) < 1e-9
        return (colour.frac(v.real), colour.frac(v.imag)), None
    al, be, res = colour.fit(seq, extlab)
    assert res < 1e-9, (seq, res)
    return al, be


def run_proc(proc, scheme, log):
    sets, extlab = diagram_sets(proc)
    projs = gen.projections(proc, scheme)
    tot = {}
    for kind, seqs in sets.items():
        exprs = []
        names = []
        for i, seq in enumerate(seqs):
            al, be = colour_coef(kind, seq, extlab)
            log.write(f'{proc} {scheme} {kind} {i}: {seq}  C2-coef {al}  CA-coef {be}\n')
            if al == (0, 0):
                continue
            dg = gen.build(seq, scheme)
            for pn, pr in projs.items():
                en = f'D{i}{pn}'
                exprs.append((en, f'(-1/2)*{cfrac(al)}', dg, pr))
                names.append((pn, en))
        name = f'{proc}_{scheme}_{kind}'
        t0 = time.time()
        gen.form_program(name, exprs, scheme)
        r = gen.run_form(name)
        log.write(f'  {name}: {len(exprs)} expressions, {time.time() - t0:.1f}s\n'); log.flush()
        acc = {pn: 0 for pn in projs}
        for pn, en in names:
            acc[pn] += r[en]
        tot[kind] = acc
    return tot


def decompose(proc, scheme, P):
    Dm = 4 if scheme == 'B' else 4 - 2 * ep
    if proc == 'GG':
        A = (P['Pg'] - P['Ppp']) / (Dm - 1)
        return {'T': -sp.I * A, 'N': sp.I * P['Ppp']}
    Q2 = -1
    M = sp.Matrix([[Dm, 1, 1, 1], [1, Dm, 1, 1], [1, 1, Dm, 1], [1, 1, 1, 1]]) * Q2
    c = M.inv() * sp.Matrix([P['P1'], P['P2'], P['P3'], P['P4']])
    return {'FA': c[0] / 2, 'FB1': -c[1], 'FB2': -c[2], 'FC': c[3]}


def main():
    log = open(os.path.join(gen.HERE, 'run.out'), 'w')
    out = {}
    for scheme in ('B', 'N'):
        X, A = subgraphs(scheme)
        out[('sub', scheme)] = (X, A)
        log.write(f'subgraph {scheme}: X = {X}\n  A = {A}\n')
    for proc in ('GG', 'GGG'):
        for scheme in ('B', 'N'):
            out[(proc, scheme)] = run_proc(proc, scheme, log)
    pickle.dump(out, open(os.path.join(gen.HERE, 'results.pkl'), 'wb'))
    log.close()


if __name__ == '__main__':
    main()
