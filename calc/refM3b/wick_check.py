"""
Independent check of the three-vector hat-moment table calc/trackM3/form_work/hm5.txt (data file
only; no trackM3 code imported).  Identity used (Gaussian/Wick, no Weingarten algebra):
take t_a (a=1,2,3) Gaussian in N dims with E[t_a^i t_b^j] = S_ab delta^ij.  Then for a FIXED
rank-r projector P (r = N-3),
   E_t[prod_m h_{a_m b_m}] = sum_{pairings p of 2n slots} r^{cyc(p v pi0)} prod_{(x,y) in p} S_{v(x)v(y)}
and the table claims E_P[prod h | T] = sum_c c(N) Tmon_c; averaging the claim over Wishart T gives
   sum_c c(N) sum_p N^{cyc(p v pi0)} prod S.
Both sides are compared EXACTLY (Fractions) at several rational N and random integer S.  Since the
Wishart map is invertible for generic N, agreement at many (N,S) checks every entry completely.
"""
import re, itertools, random, sys
from fractions import Fraction as Fr
from functools import lru_cache
TAB = sys.argv[1] if len(sys.argv) > 1 else "../trackM3/form_work/hm5.txt"
MODE = sys.argv[2] if len(sys.argv) > 2 else "hat"   # hat: rank N-3 ; bar: rank 3 (barmom.py table)
names = [(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]

def pairings(idx):
    if not idx:
        yield (); return
    f = idx[0]
    for j in range(1, len(idx)):
        for p in pairings(idx[1:j] + idx[j+1:]):
            yield ((f, idx[j]),) + p

@lru_cache(None)
def plist(n2):
    return list(pairings(tuple(range(n2))))

def ncyc(p, n2):
    par = list(range(n2))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in p:
        par[find(a)] = find(b)
    for m in range(n2//2):
        par[find(2*m)] = find(2*m+1)
    return len({find(x) for x in range(n2)})

def gauss(mon, w, S):
    """sum over pairings of w^cycles prod S, mon = list of (a,b)."""
    vec = [v for ab in mon for v in ab]
    n2 = len(vec); tot = Fr(0)
    for p in plist(n2):
        pr = Fr(1)
        for x, y in p:
            pr *= S[vec[x]-1][vec[y]-1]
        tot += pr * w**ncyc(p, n2)
    return tot

def ev_poly(s, ep):
    s = s.replace("^", "**")
    return Fr(eval(s, {"ep": ep}))

txt = open(TAB).read()
entries = []
for line in txt.splitlines():
    m = re.match(r"Fill [HB]M\(([\d,]+)\) = (.*);", line)
    if not m:
        continue
    ex = tuple(int(x) for x in m.group(1).split(","))
    terms = []
    for t in re.findall(r"rat\(([^,]+),([^)]+)\)\*([T\d\*]+|1)", m.group(2)):
        num, den, tm = t
        tl = [] if tm == "1" else [(int(x[1]), int(x[2])) for x in tm.split("*")]
        terms.append((num, den, tl))
    entries.append((ex, terms))
print("entries:", len(entries))
random.seed(7)
bad = 0; nchk = 0
for Nv in [Fr(7), Fr(11, 3), Fr(13, 2), Fr(-5, 7), Fr(23, 5)]:
    ep = (3 - Nv)/2; r = Nv - 3 if MODE == "hat" else Fr(3)
    for trial in range(2):
        A = [[random.randint(-3, 3) for _ in range(3)] for _ in range(3)]
        S = [[sum(A[i][k]*A[j][k] for k in range(3)) + (3 if i == j else 0) for j in range(3)] for i in range(3)]
        for ex, terms in entries:
            mon = []
            for nm, e in zip(names, ex):
                mon += [nm]*e
            lhs = gauss(mon, r, S)
            rhs = Fr(0)
            for num, den, tl in terms:
                rhs += ev_poly(num, ep)/ev_poly(den, ep) * gauss(tl, Nv, S)
            nchk += 1
            if lhs != rhs:
                bad += 1
                if bad < 5: print("MISMATCH", Nv, ex, lhs, rhs)
print("checked %d (entry, N, S) combinations, mismatches: %d" % (nchk, bad))
