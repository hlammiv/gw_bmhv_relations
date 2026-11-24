"""(NSf graphs: the symmetric current is used on the VP graph too.)
NS axial vertex with the symmetric BMHV current 1/2(gamma^mu g5 - g5 gamma^mu), g5 = D-dim e_ g^4
(Larin's 'sans' form, hep-ph/9302240 Eq. (sans)) instead of the e_ g^3 form: gauge (in)dependence of Z5^ns."""
import json, os, sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gen import run
import quark
from combine import trunc
ep, eta, a, nf = sp.symbols("ep eta a n_f")
Dd = sp.Symbol("D")
M = quark.gram()
def tot(cls, typ, k):
    s = 0
    for i, g in enumerate(quark.graphs(cls)):
        g2 = dict(g); g2["verts"] = {v: (typ if t == "J" else t) for v, t in g["verts"].items()}
        s += run(g2, "q%s_%s_%02d" % (cls, typ, i), proj=quark.PA, msbar=6)[k]
    return sp.expand(s)
def V(cls, k):
    s = 0
    for i, g in enumerate(quark.graphs(cls)):
        d = json.load(open(os.path.join(HERE, "results", "q%s_V_%02d.json" % (cls, i))))
        s += sp.sympify(d["res"][k], locals={"ep": ep, "eta": eta})
    return sp.expand(s)
# tree normalization of the symmetric current from a zero-loop run is not available in gen; use the
# one-loop ratio's eta-independent structure: normalize by P_k of the tree computed in FORM below
TREE = {}
import subprocess
from gen import HDR, FORM, WORK
prog = HDR + r"""
S D,PPINV;
Dimension D;
V Q;
I mu,kk1,kk2,kk3,hh1,hh2,hh3,hh4;
L T1 = (1/2)*(g_(1,mu)*e_(hh1,hh2,hh3,hh4)*g_(1,hh1,hh2,hh3,hh4)-e_(hh1,hh2,hh3,hh4)*g_(1,hh1,hh2,hh3,hh4)*g_(1,mu))*e_(mu,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1);
L T2 = (1/2)*(g_(1,mu)*e_(hh1,hh2,hh3,hh4)*g_(1,hh1,hh2,hh3,hh4)-e_(hh1,hh2,hh3,hh4)*g_(1,hh1,hh2,hh3,hh4)*g_(1,mu))*Q(mu)*e_(Q,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)*PPINV;
tracen,1;
contract;
id PPINV=1/Q.Q;
id Q.Q=1;
.sort
#write <symtree.res> "T1 = (%E);", T1
#write <symtree.res> "T2 = (%E);", T2
.end
"""
f = os.path.join(WORK, "symtree.res")
if os.path.exists(f): os.remove(f)
open(os.path.join(WORK, "symtree.frm"), "w").write(prog)
subprocess.run([FORM, "-q", "symtree.frm"], cwd=WORK, capture_output=True, stdin=subprocess.DEVNULL)
txt = open(f).read().replace("\n", "").replace(" ", "")
import re
for m in re.finditer(r"(T\d)=\((.*?)\);", txt):
    TREE[m.group(1)] = sp.sympify(m.group(2).replace("^", "**"), locals={"D": Dd}).subs(Dd, 4 - 2*ep)
print("sym tree projections:", {k: sp.factor(v) for k, v in TREE.items()})
from zns_proj import extract, load  # noqa: E402
# revised after the referee report: Z_2 and xi renormalization included (see zns_proj.py)
def get(cls, o, k):
    if o == "A":
        return sp.expand((tot(cls, "JR", k) + tot(cls, "JL", k))/2)
    return load(cls, "V", k)
tV = {"P1": M["V"][0, 0].subs(Dd, 4 - 2*ep), "P2": M["V"][1, 0].subs(Dd, 4 - 2*ep)}
extract(get, {"P1": TREE["T1"], "P2": TREE["T2"]}, tV, "symmetric-current")
