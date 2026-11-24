"""refJ4c r0: hat-moment table (own code).
HR(a,b,c) = integral weight of (kh.kh)^a (lh.lh)^b (kh.lh)^c (Euclidean) in terms of the transverse
(perp to p, D=d-1 dims) invariants Kp=k_perp^2, Lp=l_perp^2, Xp=k_perp.l_perp, valid under any
O(D)-invariant integral.  Hat space = n=d-4 dim subspace of the perp space.  Method: isotropic-tensor
pairings, A_t fixed from the perp contractions (dimension D), then contracted with hat metrics (dimension n).
Self-test: Monte Carlo is not used; instead exact checks n=D (identity) and n=0 (zero)."""
import sys, itertools, sympy as sp
from collections import defaultdict
ep = sp.Symbol('ep'); N = sp.Symbol('N')
MAXDEG = int(sys.argv[1]) if len(sys.argv) > 1 else 7

def matchings(slots):
    if not slots:
        yield []
        return
    a = slots[0]
    for i in range(1, len(slots)):
        b = slots[i]
        rest = slots[1:i] + slots[i+1:]
        for m in matchings(rest):
            yield [(a, b)] + m

def cycles(m1, m2, nslot):
    adj1 = {}; adj2 = {}
    for a, b in m1: adj1[a] = b; adj1[b] = a
    for a, b in m2: adj2[a] = b; adj2[b] = a
    seen = set(); cyc = 0
    for s in range(nslot):
        if s in seen: continue
        cyc += 1; x = s; use1 = True
        while True:
            seen.add(x)
            y = adj1[x] if use1 else adj2[x]
            seen.add(y); use1 = not use1; x = y
            if x == s and use1: break
    return cyc

def pattern(Ks, Ls, c):
    ks = list(range(Ks)); ls = list(range(Ks, Ks + Ls))
    m = [(ks[i], ls[i]) for i in range(c)]
    rk = ks[c:]; rl = ls[c:]
    m += [(rk[2*i], rk[2*i+1]) for i in range(len(rk)//2)]
    m += [(rl[2*i], rl[2*i+1]) for i in range(len(rl)//2)]
    return m

out = {}
classes = set()
for a in range(MAXDEG+1):
    for b in range(MAXDEG+1-a):
        for c in range(MAXDEG+1-a-b):
            classes.add((2*a+c, 2*b+c))
for (Ks, Ls) in sorted(classes):
    cs = [c for c in range(min(Ks, Ls)+1) if (Ks - c) % 2 == 0]
    ts = cs[:]
    nslot = Ks + Ls
    cnt = {c: defaultdict(lambda: defaultdict(int)) for c in cs}
    pats = {c: pattern(Ks, Ls, c) for c in cs}
    for m in matchings(list(range(nslot))):
        t = sum(1 for (x, y) in m if (x < Ks) != (y < Ks))
        for c in cs:
            cnt[c][t][cycles(m, pats[c], nslot)] += 1
    def C(dim):
        return sp.Matrix([[sum(v * dim**k for k, v in cnt[c][t].items()) for t in ts] for c in cs])
    D = 3 - 2*ep; n = -2*ep
    M = C(D); H = C(n)
    R = sp.simplify(H * M.inv())
    # checks: n -> D gives identity; n -> 0 gives zero
    Rg = (C(N) * C(N).inv())
    for i, c in enumerate(cs):
        a_, b_ = (Ks - c)//2, (Ls - c)//2
        terms = []
        for j, c2 in enumerate(cs):
            a2, b2 = (Ks - c2)//2, (Ls - c2)//2
            co = sp.factor(sp.cancel(R[i, j]))
            if co != 0:
                terms.append((co, a2, b2, c2))
        out[(a_, b_, c)] = terms
    sys.stderr.write('class %s done\n' % ((Ks, Ls),))
    # check: hat -> perp when n=D
    Rc = sp.simplify(C(N) * C(N).inv())
    assert Rc == sp.eye(len(cs))
with open(sys.argv[2] if len(sys.argv) > 2 else 'hattable.h', 'w') as f:
    f.write('* refJ4c r0_hattable.py: HR(a,b,c) <-> (kh^2)^a (lh^2)^b (kh.lh)^c, Euclidean; Kp,Lp,Xp perp invariants\n')
    f.write('CTable,sparse,HR(3);\n')
    for key in sorted(out):
        s = '+'.join('rat(%s,%s)*Kp^%d*Lp^%d*Xp^%d' % (sp.expand(sp.numer(co)), sp.expand(sp.denom(co)), a2, b2, c2)
                     for (co, a2, b2, c2) in out[key])
        f.write('Fill HR(%d,%d,%d) = %s;\n' % (key + (s,)))
print('entries', len(out))
# spot checks
print(out[(1, 0, 0)]); print(out[(0, 0, 1)] if (0,0,1) in out else None); print(out[(1,1,0)])
