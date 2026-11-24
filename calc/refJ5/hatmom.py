"""Referee J5: own moment table, HAT version.
Vectors v_i (i=1..3) in d dims, Q four-dimensional, Q.Q=1.  hat components live in the (d-4) = -2ep dimensional
evanescent space, which is orthogonal to Q.  With u_i = v_i - (v_i.Q) Q (in the N = d-1 space orthogonal to Q) and
Gram T_ij = u_i.u_j, O(N) invariance gives
   < prod_m (vhat_{a_m}.vhat_{b_m}) > = sum over perfect matchings p of the 2n slots  w(p) prod_{(x,y) in p} T_{slot x, slot y},
w(p) depending only on the cycle structure of p u p0 (p0 = {(a_m,b_m)}), fixed by contracting the projector identity
   E[Phat^{m1 n1}...Phat^{mn nn}] = sum_p w(p) delta_p     with every matching s:  R^{#comp(s u p0)} = sum_p w(p) N^{#comp(s u p)},
R = -2ep (rank of the hat projector), N = 3-2ep.  Own implementation (matchings by recursion, components by DFS)."""
import itertools, sympy as sp
ep = sp.Symbol('ep')
NAMES = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]

def matchings(items):
    if not items:
        return [[]]
    a = items[0]; out = []
    for i in range(1, len(items)):
        rest = items[1:i] + items[i+1:]
        for m in matchings(rest):
            out.append([(a, items[i])] + m)
    return out

def comps(p, q, n2):
    """sorted tuple of component sizes (in pairs) of the graph p u q on n2 points"""
    adj = {i: [] for i in range(n2)}
    for a, b in list(p) + list(q):
        adj[a].append(b); adj[b].append(a)
    seen = set(); sizes = []
    for s in range(n2):
        if s in seen: continue
        st = [s]; seen.add(s); c = 0
        while st:
            x = st.pop(); c += 1
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); st.append(y)
        sizes.append(c // 2)
    return tuple(sorted(sizes))

_W = {}
def weights(n, R, N):
    key = (n, R, N)
    if key in _W: return _W[key]
    n2 = 2 * n
    p0 = [(2*m, 2*m+1) for m in range(n)]
    P = matchings(list(range(n2)))
    typ = [comps(p, p0, n2) for p in P]
    types = sorted(set(typ))
    rows = []; rhs = []
    for t in types:
        s = P[typ.index(t)]
        row = [{} for _ in types]              # {number of components: multiplicity}
        for p, tp in zip(P, typ):
            d = row[types.index(tp)]; k = len(comps(s, p, n2)); d[k] = d.get(k, 0) + 1
        rows.append([sp.expand(sum(m * N**k for k, m in d.items())) for d in row]); rhs.append([sp.expand(R ** len(t))])
    from sympy.polys.matrices import DomainMatrix
    A = DomainMatrix.from_Matrix(sp.Matrix(rows)); b = DomainMatrix.from_Matrix(sp.Matrix(rhs))
    A, b = A.unify(b)
    A = A.to_field(); b = b.convert_to(A.domain)
    sol = A.lu_solve(b).to_Matrix()
    res = ({t: sp.cancel(sp.together(sol[i, 0])) for i, t in enumerate(types)}, P, typ)
    _W[key] = res
    return res

def moment(mon, R, N):
    """mon: list of (a,b); returns {sorted tuple of T index pairs: coefficient}"""
    n = len(mon)
    if n == 0: return {(): sp.Integer(1)}
    wt, P, typ = weights(n, R, N)
    lab = [x for ab in mon for x in ab]
    cnt = {}
    for p, tp in zip(P, typ):
        k = tuple(sorted(tuple(sorted((lab[x], lab[y]))) for x, y in p))
        d = cnt.setdefault(k, {})
        d[tp] = d.get(tp, 0) + 1
    out = {}
    for k, d in cnt.items():
        v = sp.cancel(sp.together(sum(m * wt[t] for t, m in d.items())))
        if v != 0: out[k] = v
    return out

def form_table(maxdeg, R=-2*ep, N=3-2*ep, name="HM"):
    L = ["CTable,sparse,%s(6);" % name]
    for deg in range(maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=6):
            if sum(ex) != deg: continue
            mon = [nm for nm, e in zip(NAMES, ex) for _ in range(e)]
            terms = []
            for tk, cc in moment(mon, R, N).items():
                num, den = sp.fraction(sp.together(cc))
                tm = "*".join("T%d%d" % p for p in tk) if tk else "1"
                terms.append("rat(%s,%s)*%s" % (sp.expand(num), sp.expand(den), tm))
            L.append("Fill %s(%s) = %s;" % (name, ",".join(map(str, ex)), "+".join(terms).replace("**", "^")))
    return "\n".join(L)

if __name__ == "__main__":
    Rs, Ns = sp.symbols('R N')
    # checks at symbolic R, N
    print("deg1:", moment([(1, 2)], Rs, Ns))
    m2 = moment([(1, 1), (2, 2)], Rs, Ns)
    print("deg2 <h11 h22>:", m2)
    # R = N must be the identity; R=0 must vanish; trace check: sum over a of h_aa-type contraction
    for n in (1, 2, 3):
        wt, P, typ = weights(n, Rs, Ns)
        ident = {t: sp.simplify(v.subs(Rs, Ns)) for t, v in wt.items()}
        print(" n=%d  R=N weights:" % n, ident, " R=0:", {t: sp.simplify(v.subs(Rs, 0)) for t, v in wt.items()})
    # complement check, degree 3: bar = full - hat.  <(T11-h11)(T12-h12)(T23-h23)>_R == <h11 h12 h23>_{N-R}
    import itertools as it
    mon = [(1, 1), (1, 2), (2, 3)]
    Ts = {}
    def Tsym(a, b):
        a, b = sorted((a, b)); return sp.Symbol("T%d%d" % (a, b))
    def val(mm, R):
        return sum(c * sp.Mul(*[Tsym(*p) for p in k]) for k, c in moment(mm, R, Ns).items())
    lhs = 0
    for r in range(len(mon) + 1):
        for sub in it.combinations(range(len(mon)), r):
            rest = [mon[i] for i in range(len(mon)) if i not in sub]
            lhs += (-1) ** r * sp.Mul(*[Tsym(*mon[i]) for i in range(len(mon)) if i not in sub]) * val([mon[i] for i in sub], Rs)
    print("complement check deg 3:", sp.simplify(lhs - val(mon, Ns - Rs)))
    # numeric Gaussian check, N=5, R=2, degree 2 : E[h12 h12] with explicit vectors (exact, by summing coordinates)
    import sys, time
    if len(sys.argv) > 1:
        t0 = time.time(); txt = form_table(int(sys.argv[1])); open("fw/hm%s.txt" % sys.argv[1], "w").write(txt)
        print("table written, Fill lines:", txt.count("Fill"), "time", round(time.time() - t0, 1))
