"""SC6: diagram sets (contents enumerated by coupling power, graphs by gen.build_graphs)."""
import itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen

GPOW = {'F': 1, 'V3': 1, 'V4': 2, 'C': 1, 'Fv': 1, 'Fk': 0, 'Gs': 0, '3s': 1, '4s': 2, '4t': 2}


def contents(next_, gpow, tree, cts, minferm=0, maxferm=9):
    out = []
    types = list(tree)
    rng = [range(0, gpow + 1) for _ in types]
    for ns in itertools.product(*rng):
        c = {t: n for t, n in zip(types, ns) if n}
        for ct in cts:
            cc = dict(c)
            if ct:
                cc[ct] = cc.get(ct, 0) + 1
            if sum(GPOW[t] * n for t, n in cc.items()) != gpow:
                continue
            nf = sum(cc.get(t, 0) for t in gen.FERM)
            if nf < minferm or nf > maxferm or nf == 1:
                continue
            if cc.get('C', 0) == 1:
                continue
            if cc not in out:
                out.append(cc)
    return out


def graphs(func, cls):
    """cls: 'one'  (one-loop, tree vertices, all graphs: fermion loop + gluon/ghost loops)
            'two'  (two-loop graphs with exactly one closed fermion loop, ghosts allowed in the search)
            'ct'   (one-loop graphs with one one-loop S2-relevant counterterm: Fk/Fv on the fermion loop, or
                    Gs/3s/4s/4t in a Yang-Mills (gluon or ghost) loop)"""
    E = 2 if func == 'GG' else 3
    res = []
    if cls == 'one':
        cs = contents(E, E, ['F', 'V3', 'V4', 'C'], [None])
        L = 1
    elif cls == 'two':
        cs = contents(E, E + 2, ['F', 'V3', 'V4', 'C'], [None], minferm=2)
        L = 2
    else:
        cs = contents(E, E + 2 - 2, ['F', 'V3', 'V4', 'C'], ['Fk', 'Fv'], minferm=2)
        cs += [c for c in contents(E, E, ['V3', 'V4', 'C'], ['Gs', '3s', '4s', '4t']) if any(t in c for t in ('Gs', '3s', '4s', '4t'))]
        L = 1
    for c in cs:
        for G in gen.build_graphs(E, c):
            if G.loops == L:
                G.content = c
                res.append(G)
    return res


if __name__ == '__main__':
    for func in ('GG', 'GGG'):
        for cls in ('one', 'two', 'ct'):
            gs = graphs(func, cls)
            byc = {}
            for G in gs:
                k = ','.join('%s%d' % (t, n) for t, n in sorted(G.content.items()))
                byc.setdefault(k, []).append(G.weight)
            print(func, cls, len(gs), {k: [str(w) for w in v] for k, v in byc.items()})
