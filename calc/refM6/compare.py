"""Compare soft-line sets in quick.out with calc/trackM6/regions3.json (by endpoints + line kind)."""
import json, sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lp_regions as m
W = json.load(open(os.path.join(os.path.dirname(__file__), "../trackM6/regions3.json")))
# worker's edge endpoints, rebuilt from trackM6 naming conventions (labels only; regions from the json)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../trackM6"))
import graphs as G  # used only to translate the worker's line labels into endpoints
wedges = {n: e for c in G.CLASSES.values() for n, e, d in c()}
def key(edges, labs):
    lab = {l: (tuple(sorted((a, b))), k) for l, a, b, k in edges}
    return tuple(sorted(lab[x] for x in labs))
cur = None; mine = {}
for line in open(os.path.join(os.path.dirname(__file__), "quick.out")):
    mm = re.match(r"^(\S.*?)\s+pts", line)
    if mm and "LP 0 " not in line:
        cur = mm.group(1).strip(); mine[cur] = set(); continue
    if line.startswith("   omega") and cur:
        soft = line.split("soft:")[1].split()
        soft = [] if soft == ["(hard)"] else [s.replace("(ph)", "") for s in soft]
        mine[cur].add(key(m.GRAPHS[cur]()[0], soft))
alias = {"V8CT E2 A B ins@L0": "V8CT E2 A B ins@S1", "V8CT E2 B A ins@L2": "V8CT E2 B A ins@S3", "V8CT E2 A Pa B Pb ins@L1": "V8CT E2 A Pa B Pb ins@S2", "V8CT E2 A B ins@L0,L1": "V8CT E2 A B ins@S1,S2"}
for n, s in mine.items():
    wn = alias.get(n, n)
    ws = {key(wedges[wn], r[0]) for r in W[wn]}
    print("%-30s mine %d  worker(%s) %d  identical %s" % (n, len(s), wn, len(ws), s == ws))
