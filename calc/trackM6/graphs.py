"""
Track M6: graph classes entering the three-loop gamma5-odd three-photon function (F9) and the
three-loop Y^2 TrY^5 fermion-photon vertex (F8), as undirected multigraphs for the region analysis.

A graph is (name, edges, deg) with
  edges = [(label, v1, v2, kind)], kind 'f' (fermion line, propagator ~ 1/k) or 'g' (photon, ~ 1/k^2,
          Feynman and (1-xi) parts have the same degree);
  deg   = {vertex: numerator degree of a two-point counterterm vertex} (kinetic insertion 1,
          photon counterterm insertion 2; ordinary vertices 0, vertex counterterms 0).
External vertices: E1 (large momentum p in), E3 (out), E2 (small momentum q in).
For the AAA function E1, E2, E3 are the three photon vertices on the closed loop (q at E2).
For the F8 vertex, E1 and E3 are the two vertices of the open fermion line (psi in at E1 with p,
psibar out at E3 with p+q) and E2 is the external-photon vertex on the closed loop.

Classes:
  T7   : genuine Tr Y^7 graphs, one closed loop with 7 vertices E1 E2 E3 Pa Pb Qa Qb, photons Pa-Pb,
         Qa-Qb: 90 orderings (same enumeration as calc/trackM3/gen3.orderings(3)).
  T52  : genuine Tr Y^5 Tr Y^2 graphs: the 12 two-loop orderings with the internal photon replaced
         by photon - bubble - photon (Pa-Ba, two fermion lines Ba-Bb, Bb-Pb).
  CT2  : counterterm graphs at O(a^3) built on the two-loop graphs: one two-point insertion
         (kinetic, degree 1) on any of the 5 fermion lines, or a photon two-point counterterm
         (degree 2) on the internal photon.  Vertex counterterms do not change the topology.
  CT1  : counterterm graphs built on the triangles: one or two kinetic insertions (on the same or on
         different lines).
  V8   : the three-loop Y^2 TrY^5 vertex graphs: closed loop E2, A, B, Pa, Pb (Pa-Pb photon), photons
         A-E1 and B-E3, open-line propagator E1-E3: 12 orderings x the 2 assignments of A/B is the
         same set (A, B are labelled), i.e. all 4!/2 = 12 cyclic orders with Pa before Pb.
"""
import itertools


def loop_edges(seq, pref="S"):
    n = len(seq)
    return [("%s%d" % (pref, i), seq[i - 1], seq[i % n], "f") for i in range(1, n + 1)]


def orderings_T7():
    rest = ["E2", "E3", "Pa", "Pb", "Qa", "Qb"]
    out = []
    for perm in itertools.permutations(rest):
        p = list(perm)
        if p.index("Pa") > p.index("Pb") or p.index("Qa") > p.index("Qb") or p.index("Pa") > p.index("Qa"):
            continue
        out.append(["E1"] + p)
    assert len(out) == 90
    return out


def orderings_2():
    out = []
    for perm in itertools.permutations(["E2", "E3", "Pa", "Pb"]):
        p = list(perm)
        if p.index("Pa") < p.index("Pb"):
            out.append(["E1"] + p)
    assert len(out) == 12
    return out


def orderings_1():
    return [["E1", "E2", "E3"], ["E1", "E3", "E2"]]


def T7():
    for s in orderings_T7():
        e = loop_edges(s) + [("Gp", "Pa", "Pb", "g"), ("Gq", "Qa", "Qb", "g")]
        yield ("T7 " + " ".join(s), e, {})


def T52():
    for s in orderings_2():
        e = loop_edges(s) + [("Ga", "Pa", "Ba", "g"), ("B1", "Ba", "Bb", "f"), ("B2", "Bb", "Ba", "f"),
                             ("Gb", "Bb", "Pb", "g")]
        yield ("T52 " + " ".join(s), e, {})


def insert(edges, label, vname, d, deg):
    """split edge `label` by a two-point vertex vname of numerator degree d"""
    out = []
    for (l, a, b, k) in edges:
        if l == label:
            out += [(l + "a", a, vname, k), (l + "b", vname, b, k)]
        else:
            out.append((l, a, b, k))
    deg = dict(deg)
    deg[vname] = d
    return out, deg


def CT2():
    for s in orderings_2():
        base = loop_edges(s) + [("Gp", "Pa", "Pb", "g")]
        for (l, a, b, k) in base:
            e, dg = insert(base, l, "K1", 1 if k == "f" else 2, {})
            yield ("CT2 %s ins@%s" % (" ".join(s), l), e, dg)


def CT1():
    for s in orderings_1():
        base = loop_edges(s)
        for (l, a, b, k) in base:
            e, dg = insert(base, l, "K1", 1, {})
            yield ("CT1 %s ins@%s" % (" ".join(s), l), e, dg)
        for i, j in itertools.combinations_with_replacement(range(3), 2):
            e, dg = insert(base, base[i][0], "K1", 1, {})
            lab = base[j][0] + ("b" if i == j else "")
            e, dg = insert(e, lab, "K2", 1, dg)
            yield ("CT1 %s ins@%s,%s" % (" ".join(s), base[i][0], base[j][0]), e, dg)


def V8():
    for perm in itertools.permutations(["A", "B", "Pa", "Pb"]):
        p = list(perm)
        if p.index("Pa") > p.index("Pb"):
            continue
        s = ["E2"] + p
        e = loop_edges(s) + [("Gp", "Pa", "Pb", "g"), ("GA", "A", "E1", "g"), ("GB", "B", "E3", "g"),
                             ("O", "E1", "E3", "f")]
        yield ("V8 " + " ".join(s), e, {})


def D2():
    """two-loop graphs without insertions (vertex counterterm graphs at O(a^3) have this topology)"""
    for s in orderings_2():
        yield ("D2 " + " ".join(s), loop_edges(s) + [("Gp", "Pa", "Pb", "g")], {})


def T1():
    for s in orderings_1():
        yield ("T1 " + " ".join(s), loop_edges(s), {})


def V8CT():
    """counterterm graphs of the F8 vertex: the outer loop over (i) the two-loop blob with one two-point
    counterterm on a closed-loop line or on the internal photon, (ii) the triangle blob (E2, A, B) with
    0, 1 or 2 kinetic insertions (vertex counterterms do not change the topology).
    This is a superset: only the 8 triangle-blob graphs, bare or with one kinetic insertion, carry
    Y^2 TrY^5 at O(a^3) (referee_report_threeloop_regions.md, R2); the others bound the powers harmlessly."""
    outer = [("GA", "A", "E1", "g"), ("GB", "B", "E3", "g"), ("O", "E1", "E3", "f")]
    for perm in itertools.permutations(["A", "B", "Pa", "Pb"]):
        p = list(perm)
        if p.index("Pa") > p.index("Pb"):
            continue
        s = ["E2"] + p
        base = loop_edges(s) + [("Gp", "Pa", "Pb", "g")]
        for (l, a, b, k) in base:
            e, dg = insert(base, l, "K1", 1 if k == "f" else 2, {})
            yield ("V8CT %s ins@%s" % (" ".join(s), l), e + outer, dg)
    for s in (["E2", "A", "B"], ["E2", "B", "A"]):
        base = loop_edges(s)
        yield ("V8CT %s" % " ".join(s), base + outer, {})
        for (l, a, b, k) in base:
            e, dg = insert(base, l, "K1", 1, {})
            yield ("V8CT %s ins@%s" % (" ".join(s), l), e + outer, dg)
        for i, j in itertools.combinations_with_replacement(range(3), 2):
            e, dg = insert(base, base[i][0], "K1", 1, {})
            e, dg = insert(e, base[j][0] + ("b" if i == j else ""), "K2", 1, dg)
            yield ("V8CT %s ins@%s,%s" % (" ".join(s), base[i][0], base[j][0]), e + outer, dg)


CLASSES = {"T7": T7, "T52": T52, "CT2": CT2, "CT1": CT1, "D2": D2, "T1": T1, "V8": V8, "V8CT": V8CT}
