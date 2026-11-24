# refL7 (referee, independent of trackL5/L6/L7 code): hat-moment averages at phat != 0
# via the O(N) Weingarten calculus.
#
# Setup (Euclidean, p^2 = 1, N = d-1 = 3-2ep, m = d-4 = -2ep, eta = phat^2):
#   k_a = alpha_a p + x_a, x_a in p-perp (N dims).  Phat = hat projector (rank m).
#   khat_a.khat_b = eta al_a al_b + al_a V_b + al_b V_a + X_ab
#   khat_a.phat   = eta al_a + V_a
#   with X_ab = x_a.A.x_b, A = Pi Phat Pi (Pi = projector on p-perp), V_a = v.x_a, v = Pi phat.
#   Invariants: tr A^k = (m-1) + (1-eta)^k,  v.A^k.v = eta (1-eta)^(k+1).
# Average over Haar O(N) acting on p-perp at fixed Gram G_ab = x_a.x_b:
#   E[<T, R^{(x)r} X>] = sum_{sigma,tau} <T,delta_sigma> Wg(sigma,tau) <delta_tau, X>.
# Wg = inverse of the pairing Gram matrix N^{cycles(sigma u tau)}; class function of the
# coset type (cycle-length partition), solved for symbolically.
import itertools, functools, sys
import numpy as np
import sympy as sp

ep, eta = sp.symbols('ep eta')
NN = 3 - 2*ep
mm = -2*ep

def pairings(r):
    if r == 0:
        return [()]
    out = []
    def rec(rem, cur):
        if not rem:
            out.append(tuple(cur)); return
        a = rem[0]
        for j in range(1, len(rem)):
            b = rem[j]
            rest = rem[1:j] + rem[j+1:]
            rec(rest, cur + [(a, b)])
    rec(list(range(r)), [])
    # convert to partner arrays
    res = []
    for pr in out:
        part = [0]*r
        for a, b in pr:
            part[a] = b; part[b] = a
        res.append(tuple(part))
    return res

def cycle_type(s, t):
    r = len(s); seen = [False]*r; parts = []
    for i in range(r):
        if seen[i]: continue
        L = 0; j = i
        while True:
            seen[j] = True; k = s[j]; seen[k] = True; L += 1
            j = t[k]
            if j == i: break
        parts.append(L)
    return tuple(sorted(parts, reverse=True))

@functools.lru_cache(None)
def weingarten(r):
    P = pairings(r)
    s0 = P[0]
    classes = sorted(set(cycle_type(s0, t) for t in P))
    cidx = {c: i for i, c in enumerate(classes)}
    reps = {}
    for t in P:
        c = cycle_type(s0, t)
        if c not in reps: reps[c] = t
    nc = len(classes)
    Nsym = sp.Symbol('N')
    C = sp.zeros(nc, nc)
    for t in P:
        lam = cidx[cycle_type(s0, t)]
        for mu, c in enumerate(classes):
            rho = reps[c]
            C[lam, mu] += Nsym**len(cycle_type(t, rho))
    ident = cidx[tuple([1]*(r//2))]
    rhs = sp.zeros(1, nc); rhs[0, ident] = 1
    w = sp.symbols('w0:%d' % nc)
    eqs = [sum(w[l]*C[l, mu] for l in range(nc)) - rhs[0, mu] for mu in range(nc)]
    sol = sp.solve(eqs, w, dict=True)[0]
    wv = [sp.factor(sol[w[l]]) for l in range(nc)]
    # class matrix
    n = len(P)
    cls = np.zeros((n, n), dtype=np.int8)
    for i, s in enumerate(P):
        for j, t in enumerate(P):
            cls[i, j] = cidx[cycle_type(s, t)]
    return P, classes, wv, cls, Nsym

def tr_A(k):
    return (mm - 1) + (1 - eta)**k
def vAv(k):
    return eta*(1 - eta)**(k + 1)

def T_contract(slots_A, slots_v, sigma):
    """slots_A: list of (i,j) A-edges; slots_v: list of slot indices with v-ends."""
    r = len(sigma)
    Aadj = {}
    for i, j in slots_A:
        Aadj[i] = j; Aadj[j] = i
    vset = set(slots_v)
    seen = [False]*r
    val = sp.Integer(1)
    # paths from v-ends
    for s in slots_v:
        if seen[s]: continue
        k = 0; cur = s
        while True:
            seen[cur] = True
            nxt = sigma[cur]; seen[nxt] = True
            if nxt in vset:
                break
            cur2 = Aadj[nxt]; k += 1
            cur = cur2
        val *= vAv(k)
    for s in range(r):
        if seen[s]: continue
        k = 0; cur = s
        while True:
            seen[cur] = True
            nxt = sigma[cur]; seen[nxt] = True
            cur2 = Aadj[nxt]; k += 1
            if cur2 == s:
                break
            cur = cur2
        val *= tr_A(k)
    return val

G = {(1, 1): sp.Symbol('G11'), (1, 2): sp.Symbol('G12'), (2, 2): sp.Symbol('G22')}
def Gab(a, b):
    return G[(min(a, b), max(a, b))]

def trunc(e, order=1):
    e = sp.expand(e)
    return sum(e.coeff(eta, k)*eta**k for k in range(order + 1))

def avg_XV(Xlist, Vlist, order=1):
    """E[prod X_ab * prod V_c] ; Xlist list of (a,b), Vlist list of labels."""
    r = 2*len(Xlist) + len(Vlist)
    if r % 2: return sp.Integer(0)
    if r == 0: return sp.Integer(1)
    labels = []; Aed = []; vs = []
    for (a, b) in Xlist:
        i = len(labels); labels += [a, b]; Aed.append((i, i + 1))
    for c in Vlist:
        vs.append(len(labels)); labels.append(c)
    P, classes, wv, cls, Nsym = weingarten(r)
    tvals = {}; tg = np.zeros(len(P), dtype=np.int64); tlist = []
    for i, s in enumerate(P):
        v = trunc(T_contract(Aed, vs, s), order)
        if v not in tvals:
            tvals[v] = len(tlist); tlist.append(v)
        tg[i] = tvals[v]
    gvals = {}; gg = np.zeros(len(P), dtype=np.int64); glist = []
    for j, t in enumerate(P):
        mon = sp.Integer(1)
        for i in range(r):
            if i < t[i]: mon *= Gab(labels[i], labels[t[i]])
        if mon not in gvals:
            gvals[mon] = len(glist); glist.append(mon)
        gg[j] = gvals[mon]
    nc = len(classes)
    cnt = np.zeros((len(tlist), len(glist), nc), dtype=np.int64)
    I = np.repeat(tg, len(P)); J = np.tile(gg, len(P))
    np.add.at(cnt, (I, J, cls.ravel().astype(np.int64)), 1)
    wvN = [w.subs(Nsym, NN) for w in wv]
    res = 0
    for a in range(len(tlist)):
        for b in range(len(glist)):
            c = sum(int(cnt[a, b, l])*wvN[l] for l in range(nc) if cnt[a, b, l])
            if c != 0:
                res += tlist[a]*c*glist[b]
    return trunc(sp.together(res), order)

al = {1: sp.Symbol('al1'), 2: sp.Symbol('al2')}

@functools.lru_cache(None)
def avg_monomial(e11, e12, e22, e1p, e2p, order=1):
    """E[ H11^e11 H12^e12 H22^e22 P1^e1p P2^e2p ] at fixed alpha, G; truncated at eta^order."""
    # expand each H, P into pieces: ('c', coeff) scalar, ('V', label), ('X',(a,b))
    factors = []
    for (a, b), e in (((1, 1), e11), ((1, 2), e12), ((2, 2), e22)):
        for _ in range(e):
            factors.append([(eta*al[a]*al[b], [], []), (al[a], [], [b]), (al[b], [], [a]), (sp.Integer(1), [(a, b)], [])])
    for a, e in ((1, e1p), (2, e2p)):
        for _ in range(e):
            factors.append([(eta*al[a], [], []), (sp.Integer(1), [], [a])])
    acc = {}
    for combo in itertools.product(*factors):
        c = sp.Integer(1); X = []; V = []
        for (cc, xx, vv) in combo:
            c *= cc; X += xx; V += vv
        # power counting in eta: explicit eta in c plus len(V)/2
        ne = sp.degree(c, eta) if c.has(eta) else 0
        if ne + len(V)/2 > order: continue
        key = (tuple(sorted(X)), tuple(sorted(V)))
        acc[key] = acc.get(key, 0) + c
    res = 0
    for (X, V), c in acc.items():
        res += c*avg_XV(list(X), list(V), order)
    return trunc(sp.expand(res), order)

if __name__ == '__main__':
    # quick self-test at eta=0: E[H11] = m G11 / N
    print(sp.simplify(avg_monomial(1, 0, 0, 0, 0) - (mm*sp.Symbol('G11')/NN + 0)))
