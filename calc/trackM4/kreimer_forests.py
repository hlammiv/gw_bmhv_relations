"""
Track M4 (a): is the trackM3 three-loop rule literally Kreimer's 1994 prescription?

For every three-loop Y^2 TrY^5 vertex graph (open fermion line, two photons to a closed loop with five
vertices e1, e2 (photons to the open line), e3 (external photon), A, B (internal photon)) this script
  1. builds the FULL three-loop graph (both attachment orders on the open line),
  2. enumerates all 2^9 - 1 subsets of internal lines, keeps the 1PI ones (connected, bridgeless,
     at least one loop), computes the superficial degree omega = 4 L - 2 n_photon - n_fermion
     (covariant gauge: every photon line ~ 1/q^2),
  3. for every exterior vertex e_i of the fermion loop finds Kreimer's maximal forest of i
     (hep-ph/9401354 App. C: the maximal normal forest through which the loop's charge line runs at i)
     and Chen's oVFF (2304.13814 Step 1: maximal 1PI subgraph with the fermion chain open at e_i and
     external legs = two loop-fermion lines + the boson at e_i; NO power counting),
  4. derives Kreimer's reading slots i+ (first vertex of the forest) and iI (propagator leaving it),
  5. compares the resulting (i+ + iI)/2 slot weights, and the Bose weights 1/3 over the exterior
     couplings (Kreimer p.4 "1/3 sum (3 reading possibilities)", Chen FCdefG / App. A E_Q), with the
     rule used by calc/trackM/m3_ndr_reading.wl, m4_bose_sum.wl, calc/trackM3/ndr_order_e.wl
     (sOut[v] and bose[]), re-implemented here verbatim from the Mathematica source.
Slot convention (as in calc/trackM/m_gen.wl): string tr[V1 S1 V2 S2 ... V5 S5]; slot s = position
after the s-th element; "before V_j" = 2j-2, "after V_j" = 2j-1 (mod 10).
"""
import itertools
from fractions import Fraction

LOOPV = ["A", "B", "e1", "e2", "e3"]


def seqs2():
    return [["A"] + list(p) for p in itertools.permutations(["B", "e1", "e2", "e3"])]


def build_graph(seq, order):
    """internal lines: name -> (kind, v1, v2).  order = 0: e1-photon on o1, e2-photon on o2; 1: swapped."""
    n = len(seq)
    L = {}
    for i in range(n):           # S_{i+1} joins V_{i+1} and V_{i+2}
        L["S%d" % (i + 1)] = ("f", "L%d" % (i + 1), "L%d" % ((i + 1) % n + 1))
    pos = {v: i + 1 for i, v in enumerate(seq)}
    L["gAB"] = ("p", "L%d" % pos["A"], "L%d" % pos["B"])
    oa, ob = ("o1", "o2") if order == 0 else ("o2", "o1")
    L["g1"] = ("p", "L%d" % pos["e1"], oa)
    L["g2"] = ("p", "L%d" % pos["e2"], ob)
    L["F"] = ("f", "o1", "o2")
    ext = {"o1": ["fermion"], "o2": ["fermion"], "L%d" % pos["e3"]: ["photon"]}
    return L, pos, ext


def components(vs, es):
    par = {v: v for v in vs}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in es:
        par[f(a)] = f(b)
    return len({f(v) for v in vs})


def is_1pi(lines, L):
    es = [(L[l][1], L[l][2]) for l in lines]
    vs = set(x for e in es for x in e)
    if components(vs, es) != 1:
        return False
    loops = len(es) - len(vs) + 1
    if loops < 1:
        return False
    for i in range(len(es)):
        rest = es[:i] + es[i + 1:]
        vr = set(x for e in rest for x in e) | set(es[i])
        if components(vr, rest) != 1:
            return False
    return True


def omega(lines, L):
    es = [(L[l][1], L[l][2]) for l in lines]
    vs = set(x for e in es for x in e)
    loops = len(es) - len(vs) + 1
    nph = sum(1 for l in lines if L[l][0] == "p")
    nf = sum(1 for l in lines if L[l][0] == "f")
    return 4*loops - 2*nph - nf, loops


def ext_legs(lines, L, ext):
    """external legs of a subgraph: lines of G at its vertices that are not in it, plus G's own legs."""
    vs = set(x for l in lines for x in L[l][1:])
    legs = []
    for nm, (k, a, b) in L.items():
        if nm in lines:
            continue
        for v in (a, b):
            if v in vs:
                legs.append((nm, k, v))
    for v, ls in ext.items():
        if v in vs:
            for k in ls:
                legs.append(("ext", "f" if k == "fermion" else "p", v))
    return legs


def all_1pi(L):
    names = list(L)
    out = []
    for r in range(1, len(names) + 1):
        for sub in itertools.combinations(names, r):
            if is_1pi(sub, L):
                w, lp = omega(sub, L)
                out.append((frozenset(sub), w, lp))
    return out


def screening(sub, L, pos, v, seq):
    """does the loop's charge line run through vertex v inside sub (both adjacent loop lines in sub)?
    returns the contiguous block (a, b) of loop positions [V_a ... V_b] covered by sub around v."""
    n = len(seq)
    p = pos[v]
    left = "S%d" % ((p - 2) % n + 1)     # S_{p-1}: line between V_{p-1} and V_p
    right = "S%d" % p                    # S_p: between V_p and V_{p+1}
    if left not in sub or right not in sub:
        return None
    if all("S%d" % i in sub for i in range(1, n + 1)):
        return None                      # whole loop: not an open-chain forest of v
    a = p
    while "S%d" % ((a - 2) % n + 1) in sub:   # extend to the left while the line left of V_a is in sub
        a = (a - 2) % n + 1
    b = p
    while "S%d" % b in sub:                    # extend to the right while the line right of V_b is in sub
        b = b % n + 1
    return a, b


def kreimer_slots(seq, order, verbose=False):
    L, pos, ext = build_graph(seq, order)
    subs = all_1pi(L)
    G = frozenset(L)
    blob = frozenset(["S%d" % i for i in range(1, 6)] + ["gAB"])
    divergent = [(s, w) for s, w, lp in subs if w >= 0 and s != G]
    n = len(seq)
    res = {}
    info = {}
    for v in ("e1", "e2", "e3"):
        # Kreimer: normal (proper, divergent) forests through which the charge line runs at v,
        # restricted to subdivergences OF THE FERMION LOOP (subgraphs of the blob, blob excluded)
        cands = []
        for s, w in divergent:
            if not s <= blob or s == blob:
                continue
            blk = screening(s, L, pos, v, seq)
            if blk is not None:
                cands.append((s, w, blk))
        # also record any divergent subgraph through v that is NOT a subgraph of the blob (should be none)
        outside = [(s, w) for s, w in divergent if not s <= blob and screening(s, L, pos, v, seq)]
        # Chen oVFF: 1PI, charge line open at v, external legs = 2 loop fermions + boson at v only
        chen = []
        for s, w, lp in subs:
            if s == G or not s <= blob or s == blob:
                continue
            blk = screening(s, L, pos, v, seq)
            if blk is None:
                continue
            legs = ext_legs(s, L, ext)
            nf = sum(1 for x in legs if x[1] == "f")
            nb = [x for x in legs if x[1] == "p"]
            if nf == 2 and len(nb) == 1 and nb[0][2] == "L%d" % pos[v]:
                chen.append((s, blk))
        if cands:
            mx = [c for c in cands if not any(c[0] < d[0] for d in cands)]
            assert len(mx) == 1, (seq, v, mx)
            a, b = mx[0][2]
        else:
            a = b = pos[v]
        if chen:
            mc = [c for c in chen if not any(c[0] < d[0] for d in chen)]
            assert len(mc) == 1
            ca, cb = mc[0][1]
        else:
            ca = cb = pos[v]
        iplus = (2*a - 2) % (2*n)            # gamma5 placed directly before the first forest vertex
        iI = (2*b - 1) % (2*n)               # directly after the last forest vertex (head of the leaving line)
        res[v] = {iplus: Fraction(1, 2)}
        res[v][iI] = res[v].get(iI, 0) + Fraction(1, 2)
        info[v] = dict(forest=(a, b), chen=(ca, cb), n_cand=len(cands), outside=outside,
                       omega=[w for _, w, _ in cands])
    return res, info, divergent, blob


# ---- verbatim re-implementation of sOut / sSym / bose from calc/trackM3/ndr_order_e.wl ----
def m_pos(seq, v):
    return seq.index(v) + 1


def m_after(seq, v):
    return 2*m_pos(seq, v) - 1


def m_before(seq, v):
    return 2*m_pos(seq, v) - 2


def cyc(seq, i):
    return seq[(i - 1) % len(seq)]


def straddled(seq, v):
    p = m_pos(seq, v)
    return sorted([cyc(seq, p - 1), cyc(seq, p + 1)]) == ["A", "B"]


def sOut(v, seq):
    p = m_pos(seq, v)
    if straddled(seq, v):
        return [(Fraction(1, 2), m_after(seq, cyc(seq, p + 1)) % 10), (Fraction(1, 2), m_before(seq, cyc(seq, p - 1)) % 10)]
    return [(Fraction(1, 2), m_after(seq, v) % 10), (Fraction(1, 2), m_before(seq, v) % 10)]


def as_dict(lst):
    d = {}
    for w, s in lst:
        d[s] = d.get(s, 0) + w
    return d


def chen_EQ():
    """Chen App. A: smallest set of boson lines of the big graph whose cut isolates the fermion loop
    into a 1PI subgraph; candidates are the boson lines with both ... (here: g1, g2, gAB) plus the
    external photon.  Returns the minimal cut set (same for all orderings)."""
    L, pos, ext = build_graph(seqs2()[0], 0)
    blob_lines = set("S%d" % i for i in range(1, 6))
    best = None
    for r in range(0, 4):
        for cut in itertools.combinations(["g1", "g2", "gAB"], r):
            keep = [l for l in L if l not in cut]
            # component containing the loop lines, using only kept lines
            es = [(L[l][1], L[l][2]) for l in keep]
            # loop isolated iff no kept line connects a loop vertex to a non-loop vertex
            loopv = set(x for l in blob_lines for x in L[l][1:])
            leak = [l for l in keep if (L[l][1] in loopv) != (L[l][2] in loopv)]
            if not leak:
                best = cut
                break
        if best is not None:
            break
    return best


if __name__ == "__main__":
    nmis = 0
    nchen = 0
    nout = 0
    allw = set()
    for order in (0, 1):
        for seq in seqs2():
            res, info, divergent, blob = kreimer_slots(seq, order)
            for v in ("e1", "e2", "e3"):
                mine = res[v]
                ref = as_dict(sOut(v, seq))
                if mine != ref:
                    nmis += 1
                    print("MISMATCH", order, seq, v, mine, ref)
                if info[v]["chen"] != info[v]["forest"]:
                    nchen += 1
                nout += len(info[v]["outside"])
            allw |= {(tuple(sorted(s)), w) for s, w in divergent}
    print("orderings: 24 loop orderings x 2 open-line attachment orders = 48 three-loop graphs, 3 exterior vertices each")
    print("Kreimer (i+ + iI)/2 slots derived from the forest structure vs trackM3 sOut rule: mismatches =", nmis)
    print("Chen oVFF (maximal 1PI non-singlet vertex subgraph, no power counting) differs from Kreimer forest:", nchen, "cases")
    print("divergent proper subgraphs through an exterior vertex that are not subgraphs of the blob:", nout)
    # catalogue of proper divergent 1PI subgraphs, by type
    kinds = {}
    for (s, w) in allw:
        s = set(s)
        if s == {"S1", "S2", "S3", "S4", "S5", "gAB"}:
            k = "two-loop blob (closed loop + internal photon)"
        elif "gAB" in s and len(s) == 3:
            k = "one-loop vertex correction on the loop"
        elif "gAB" in s and len(s) == 2:
            k = "one-loop self-energy on the loop"
        else:
            k = "other: " + ",".join(sorted(s))
        kinds.setdefault(k, set()).add(w)
    print("proper divergent 1PI subgraphs of the 48 graphs (type: omega values):")
    for k, ws in sorted(kinds.items()):
        print("   %-55s omega = %s" % (k, sorted(ws)))
    # most negative non-blob subgraphs containing the open line, for the record
    L, pos, ext = build_graph(seqs2()[0], 0)
    worst = max((w for s, w, lp in all_1pi(L) if "F" in s and s != frozenset(L)), default=None)
    print("largest omega of a proper 1PI subgraph containing the open-line propagator:", worst)
    print("Chen App. A minimal boson cut isolating the loop:", chen_EQ(), "-> E_Q = {k, -k, 0}: three exterior legs, Bose weight 1/3 each")
    print("Kreimer p.4: '1/3 Sum (3 reading possibilities)'; trackM bose[]: weight 1/3 per exterior leg  -> identical")
    # explicit table for a few orderings
    print("\nexamples (ordering: leg -> forest block [V_a..V_b], slots {slot: weight}):")
    for seq in seqs2()[:6]:
        res, info, _, _ = kreimer_slots(seq, 0)
        print("  ", " ".join(seq), " | ", "; ".join("%s: [%d..%d] %s" % (v, *info[v]["forest"], dict(res[v])) for v in ("e1", "e2", "e3")))
    ns = sum(1 for seq in seqs2() for v in ("e1", "e2", "e3") if straddled(seq, v))
    print("\nscreened (vertex-correction) cases per open-line order: %d of 72; example:" % ns)
    seq = ["A", "e1", "B", "e2", "e3"]
    res, info, _, _ = kreimer_slots(seq, 0)
    print("  ", " ".join(seq), " | ", "; ".join("%s: [%d..%d] %s" % (v, *info[v]["forest"], dict(res[v])) for v in ("e1", "e2", "e3")),
          " | sOut e1:", as_dict(sOut("e1", seq)))
