"""Checks of the scalar integral engine: F(1,1,1,1,1)=6 zeta3, IBP identities."""
import sympy as sp
from engine import *
print("F11111 =", series_of(F2(1,1,1,1,1), 1))
print("F1111,0 =", series_of(F2(1,1,1,1,0), 0))
print("weights:", {gkey_weight(k) for k in F2(1,1,1,1,1)}, {gkey_weight(k) for k in F2(2,0,1,1,1)}, {gkey_weight(k) for k in F2(-1,1,1,2,1)})
# IBP checks not used in the construction.
def Fs(*a): return F2(*a)
def comb_(terms):
    out={}
    for c,a in terms: out=vadd(out,Fs(*a),c)
    return out
d=4-2*e
import itertools, random
random.seed(1)
bad=0; n=0
for a in itertools.product([-1,0,1,2],repeat=5):
    if random.random()>0.06: continue
    a1,a2,a3,a4,a5=a
    # (i) d/dl1 . l1 :  d - 2a1 - a3 - a5 - a3 3+(1- - Q) - a5 5+(1- - 2-) = 0
    r1=comb_([(d-2*a1-a3-a5,a),(-a3,(a1-1,a2,a3+1,a4,a5)),(a3,(a1,a2,a3+1,a4,a5)),
              (-a5,(a1-1,a2,a3,a4,a5+1)),(a5,(a1,a2-1,a3,a4,a5+1))])
    # (ii) d/dl1 . (l1-k): d - a1 - 2a3 - a5 - a1 1+(3- - Q) - a5 5+(3- - 4-)
    r2=comb_([(d-a1-2*a3-a5,a),(-a1,(a1+1,a2,a3-1,a4,a5)),(a1,(a1+1,a2,a3,a4,a5)),
              (-a5,(a1,a2,a3-1,a4,a5+1)),(a5,(a1,a2,a3,a4-1,a5+1))])
    # (iii) triangle rule on the l2 side
    r3=comb_([(d-a2-a4-2*a5,a),(-a2,(a1,a2+1,a3,a4,a5-1)),(a2,(a1-1,a2+1,a3,a4,a5)),
              (-a4,(a1,a2,a3,a4+1,a5-1)),(a4,(a1,a2,a3-1,a4+1,a5))])
    n+=1
    for r in (r1,r2,r3):
        if r:
            s=sp.simplify(series_of(r,1))
            if s!=0: bad+=1; print("FAIL",a,s)
print("IBP identities tested on",n,"index sets, failures:",bad)
