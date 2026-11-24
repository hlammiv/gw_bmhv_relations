"""Referee J4f: open-line graphs, divergent 1PI subgraphs, forests (sets of disjoint maximal elements) and the
generated counterterms K Rbar gamma, written from scratch (no worker code).

A base graph is a list of nodes ('V',pid) | ('SL',lab) | ('MV',lab) and the site (a prop index, or 'MV').
Labels lab -> sympy coefficient via COEF.  Divergent 1PI subgraphs of an open line without fermion loops are node
segments [a,b] whose end nodes are photon vertices with partners inside, every prop of the segment spanned by an
internal photon, and with 0 (self-energy) or 1 (vertex) photon legs; the site (and an MV node) must lie outside.
"""
import itertools, json, os, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rp
from rp import ep, xi, L, I, trunc, pole, say

COEF = {}


def partners(nodes):
    pos = {}
    for i, nd in enumerate(nodes):
        if nd[0] in ('V', 'G'): pos.setdefault(nd[1], []).append(i)
    part = {}
    for p, l in pos.items():
        if len(l) == 2: part[l[0]] = l[1]; part[l[1]] = l[0]
    return part


def segments(nodes, site_prop=None, site_node=None, whole_ok=False):
    """divergent 1PI segments (a,b,kind) ; kind 'S' or ('V', legnode)"""
    n = len(nodes)
    part = partners(nodes)
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            if (a, b) == (0, n - 1) and not whole_ok: continue
            if site_prop is not None and a <= site_prop < b: continue
            if site_node is not None and a <= site_node <= b: continue
            if any(nodes[i][0] == 'MV' for i in range(a, b + 1)): continue
            ok = True
            for e in (a, b):
                if nodes[e][0] != 'V' or not (a <= part.get(e, -1) <= b): ok = False
            if not ok: continue
            legs = [i for i in range(a, b + 1) if (nodes[i][0] == 'V' and not (a <= part[i] <= b)) or nodes[i][0] == 'CV']
            if len(legs) > 1: continue
            spanned = all(any(u <= i < part[u] and part[u] <= b and u >= a for u in part if u < part[u]) for i in range(a, b))
            if not spanned: continue
            out.append((a, b, 'S' if not legs else ('V', legs[0])))
    return out


def antichains(segs):
    """sets of pairwise disjoint segments (no common node), including the empty set"""
    segs = sorted(segs)
    res = [[]]
    def rec(start, cur, last_b):
        for i in range(start, len(segs)):
            a, b, k = segs[i]
            if a > last_b:
                nxt = cur + [segs[i]]
                res.append(nxt)
                rec(i + 1, nxt, b)
    rec(0, [], -1)
    return res


def canon(nodes):
    """relabel photon ids by first appearance"""
    mp = {}; out = []
    for nd in nodes:
        if nd[0] in ('V', 'G'):
            if nd[1] not in mp: mp[nd[1]] = 'a%d' % len(mp)
            out.append((nd[0], mp[nd[1]]))
        else: out.append(tuple(nd))
    return out


def nodecoef(nodes):
    c = 1
    for nd in nodes:
        if nd[0] in ('SL', 'MV') and len(nd) > 1: c *= COEF[nd[1]]
    return c


def reduce(nodes, props, M, ctv):
    """contract each (a,b,kind) in M; ctv(seg) -> K value kappa; returns (nodes, props, coeff)"""
    nn, pp, coef = [], [], 1
    i = 0
    Ms = {a: (a, b, k) for a, b, k in M}
    while i < len(nodes):
        if i in Ms:
            a, b, k = Ms[i]
            kap = ctv(nodes, a, b, k)
            coef *= -kap
            if k == 'S': nn.append(('SL',))
            elif nodes[k[1]][0] == 'CV': nn.append(('MV',))     # vertex counterterm at the subgraph's own current
            else: nn.append(('G', nodes[k[1]][1]))
            if b < len(props): pp.append(props[b])
            i = b + 1
        else:
            nn.append(nodes[i])
            if i < len(props): pp.append(props[i])
            i += 1
    return nn, pp[:len(nn) - 1], coef


def porder(e):
    e = sp.expand(e)
    return max([0] + [-rp.edeg(t) for t in sp.Add.make_args(e) if rp.edeg(t) < 0])


CT = {}
CTFILE = os.path.join(rp.FW, 'ct_%s.json' % rp.XI)
if os.path.exists(CTFILE):
    CT = {k: sp.sympify(v, locals={'ep': ep, 'xi': xi}) for k, v in json.load(open(CTFILE)).items()}


def ctv(nodes, a, b, kind):
    """kappa = K Rbar of the segment's amplitude coefficient (a for self-energies, I*x for vertices)"""
    sub = []
    for i in range(a, b + 1):
        nd = nodes[i]
        if kind != 'S' and i == kind[1]: sub.append(('CV',))
        else: sub.append(nd)
    sub = canon(sub)
    key = json.dumps(sub)
    if key in CT: return CT[key]
    proj = 'S' if kind == 'S' else 'X'
    props = ['P'] * (len(sub) - 1)
    segs = segments(sub)
    tot = 0; ty = 0
    for M in antichains(segs):
        nn, pp, c = reduce(sub, props, M, ctv)
        k = porder(c)
        ch = rp.Chain(nn, pp, coeff=c*nodecoef(nn), proj=proj)
        res = rp.direct(ch, acc=k, name='ct' + key)
        if proj == 'S': tot += res['a']
        else: tot += I*res['x']; ty += I*res['y']
    kap = pole(tot)
    assert not kap.has(L), ('non-local counterterm', key, kap)
    if proj == 'X': assert pole(ty) == 0, ('pole in second vertex structure', key, pole(ty))
    CT[key] = sp.expand(kap)
    json.dump({k: str(v) for k, v in CT.items()}, open(CTFILE, 'w'), indent=0)
    say('  K Rbar %s = %s' % (key, sp.factor(kap)))
    return CT[key]


def group(nodes, site, name='', acc=0):
    """sum over forests avoiding the site; site = prop index or ('node', i) for an MV site"""
    props = ['P'] * (len(nodes) - 1)
    if isinstance(site, int):
        props[site] = 'SITE'; segs = segments(nodes, site_prop=site)
    else:
        segs = segments(nodes, site_node=site[1])
    tx = 0; ty = 0; info = []
    for M in antichains(segs):
        nn, pp, c = reduce(nodes, props, M, ctv)
        k = porder(c)
        ch = rp.Chain(nn, pp, coeff=c*nodecoef(nn), proj='X')
        res = rp.direct(ch, acc=acc + k, name='%s M=%s' % (name, [(a, b) for a, b, _ in M]))
        tx += trunc(res['x'], acc); ty += trunc(res['y'], acc)
        info.append([(a, b) for a, b, _ in M])
    return sp.expand(tx), sp.expand(ty), segs, info


def rule_group(nodes, site, name='', acc=0):
    """hard region of the group by the rule (no soft regions handled here); returns (x, cs)"""
    props = ['P'] * (len(nodes) - 1)
    props[site] = 'SITE'
    segs = segments(nodes, site_prop=site)
    cs = {}
    for M in antichains(segs):
        nn, pp, c = reduce(nodes, props, M, ctv)
        k = porder(c)
        ch = rp.Chain(nn, pp, coeff=c*nodecoef(nn), proj='X')
        j, cv = rp.rule_piece(ch, acc=acc + k, name='%s rule M=%s' % (name, [(a, b) for a, b, _ in M]))
        cs[j] = sp.expand(cs.get(j, 0) + cv)
    cs = {j: trunc(v, acc) for j, v in cs.items()}
    return rp.lemma(cs, acc), cs


def graphs(nph):
    """1PI open-line graphs with nph photons: list of (name, nodes)"""
    n = 2*nph
    out = []
    def matchings(s):
        if not s: yield []; return
        a = s[0]
        for i in range(1, len(s)):
            for m in matchings(s[1:i] + s[i + 1:]): yield [(a, s[i])] + m
    for m in matchings(list(range(n))):
        if all(any(a <= i < b for a, b in m) for i in range(n - 1)):
            nodes = [None]*n
            for t, (a, b) in enumerate(m):
                nodes[a] = ('V', 'p%d' % t); nodes[b] = ('V', 'p%d' % t)
            out.append(('g' + ''.join('%d%d' % ab for ab in m), nodes))
    return out
