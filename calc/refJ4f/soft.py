"""Referee J4f: the rule with soft regions (own implementation; no worker code).
G(s, p) at large s: hard region (rp.rule_piece, p = 0) plus, for every forest term T and every proper 1PI
self-energy segment H of T that contains the site (H hard, ~sqrt(s); the rest soft, ~p), the factorised term
    h_H(s) * S_{T/H}(p),   h_H(s) = sum_j h_j s^{-j ep}  (rule-mode value of H alone at zero external momentum),
S = direct d-dim value of T with H replaced by its zero-momentum current i gbar^mu (CV node).
Mode lemma on the sum: x = e^{ep gE}/Gamma(1-ep) sum_j (-C_j/(1+j)),  C_j = c_j^hard + sum h_j S.
Usage: RJ_XI=... python3 -I soft.py <graph> <site>   (writes fw/st_<XI>/rulefull_<g>_s<s>.json)"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import rp, gr
from rp import ep, xi, L, I, trunc, pole, say


def reduce_c(nodes, props, M):
    nn, pp, cf = [], [], []
    i = 0
    Ms = {a: (a, b, k) for a, b, k in M}
    while i < len(nodes):
        if i in Ms:
            a, b, k = Ms[i]
            kap = gr.ctv(nodes, a, b, k)
            cf.append(-kap)
            if k == 'S': nn.append(('SL',))
            else: nn.append(('G', nodes[k[1]][1]))
            if b < len(props): pp.append(props[b])
            i = b + 1
        else:
            nd = nodes[i]
            nn.append(nd)
            cf.append(gr.COEF[nd[1]] if nd[0] in ('SL', 'MV') and len(nd) > 1 else 1)
            if i < len(props): pp.append(props[i])
            i += 1
    return nn, pp[:len(nn) - 1], cf


def hard_se_segments(nodes, js):
    """proper 1PI self-energy segments containing prop js; end nodes V or G with partner inside"""
    n = len(nodes)
    part = gr.partners(nodes)
    out = []
    for a in range(0, js + 1):
        for b in range(js + 1, n):
            if (a, b) == (0, n - 1): continue
            if any(nodes[e][0] not in ('V', 'G') or not (a <= part.get(e, -1) <= b) for e in (a, b)): continue
            if any(nodes[i][0] in ('V', 'G') and not (a <= part[i] <= b) for i in range(a, b + 1)): continue
            if any(nodes[i][0] in ('MV', 'CV') for i in range(a, b + 1)): continue
            if not all(any(a <= u <= i < part[u] <= b for u in part if u < part[u]) for i in range(a, b)): continue
            out.append((a, b))
    return out


def prod(l):
    c = 1
    for x in l: c *= x
    return c


def rule_full(nodes, site, name=''):
    props = ['P'] * (len(nodes) - 1)
    props[site] = 'SITE'
    segs = gr.segments(nodes, site_prop=site)
    C = {}           # j -> coefficient (with L for soft terms), x projection
    Cy = {}
    nsoft = 0; regions = []
    for M in gr.antichains(segs):
        nn, pp, cf = reduce_c(nodes, props, M)
        c = prod(cf); k = gr.porder(c)
        ch = rp.Chain(nn, pp, coeff=c, proj='X')
        j, cv = rp.rule_piece(ch, acc=k, name='%s hard M=%s' % (name, [(a, b) for a, b, _ in M]))
        C[j] = sp.expand(C.get(j, 0) + cv)
        js = pp.index('SITE')
        for (a, b) in hard_se_segments(nn, js):
            cH = prod(cf[a:b + 1]); cS = prod(cf[:a] + cf[b + 1:])
            Hch = rp.Chain(nn[a:b + 1], pp[a:b], coeff=cH, proj='X')
            jh, hv = rp.rule_piece(Hch, acc=gr.porder(cH) + 3, name='%s softH M=%s H=%s' % (name, [(u, v) for u, v, _ in M], (a, b)))
            Snodes = nn[:a] + [('CV',)] + nn[b + 1:]
            Sprops = pp[:a] + pp[b:]
            Sch = rp.Chain(Snodes, Sprops, coeff=cS, proj='X')
            sv = rp.direct(Sch, acc=gr.porder(cS) + 3, name='%s softS M=%s H=%s' % (name, [(u, v) for u, v, _ in M], (a, b)))
            C[jh] = sp.expand(C.get(jh, 0) + trunc(sp.expand(hv*sv['x']), 0))
            Cy[jh] = sp.expand(Cy.get(jh, 0) + trunc(sp.expand(hv*sv['y']), 0))
            nsoft += 1; regions.append(([(u, v) for u, v, _ in M], (a, b), jh))
    C = {j: trunc(v, 0) for j, v in C.items()}
    x = rp.lemma(C, 0)
    y = rp.lemma(Cy, 0) if Cy else 0
    # (H2): large-s form pole-free for all ln s and L
    ls = sp.Symbol('ls')
    def h2(D):
        tot = sum(c*sp.series(sp.exp(-j*ep*ls), ep, 0, 6).removeO() for j, c in D.items())
        return sp.simplify(pole(sp.expand(tot))) == 0
    return sp.expand(x), sp.expand(y), C, Cy, h2(C) and (h2(Cy) if Cy else True), regions


if __name__ == '__main__':
    import y6
    g, s = sys.argv[1], int(sys.argv[2])
    x, y, C, Cy, h2, regions = rule_full(y6.G3[g], s, '%s s%d' % (g, s))
    say('%s s%d rule (hard + soft): x = %s ; y = %s ; (H2) pole-free incl. soft: %s ; soft regions: %d %s' % (g, s, y6.show(x), y6.show(y), h2, len(regions), regions))
    lit = rp.trunc(sp.expand(sum(-c for c in C.values())*sp.series(sp.exp(-sum(sp.Symbol('z%d' % k)*ep**k/k for k in range(2, 6))), ep, 0, 6).removeO()), 0)
    d = {'x': x, 'y': y, 'h2': h2, 'nsoft': len(regions), 'xlit': lit}
    d.update({'C%d' % j: c for j, c in C.items()})
    y6.save('rulefull_%s_s%d' % (g, s), d)
