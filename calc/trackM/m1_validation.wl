(* Track M, validation of the machinery (nothing here uses a Track M target).
   1. chirality: block trace = explicit tr[gamma P_R S gamma P_R S ...]
   2. tr5 formula against explicit 4x4 matrices (6 and 8 gamma matrices, random integer vectors, d -> 4)
   3. gamma5-even two-loop benchmark with THIS generator: photon two-point N(xi) = (17+5 xi)/48 (Track H / 2312.11291), one loop -1/3
   4. QED (d-dimensional traces) two-loop photon two-point function is transverse: p.Pi.p = 0 *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "m_gen.wl"}]];
SeedRandom[7];
rv := RandomInteger[{-5, 5}, 4];
(* 1 *)
Module[{vs = {2, 4, 1, 3, 2}, ts = {1, 2, 3, 4, 1}, num, a, b},
  a = chainTr[vs, ts];
  b = Tr[Dot @@ Flatten[MapThread[{gm[[#1]], PR, lineSl[[#2]]} &, {vs, ts}], 1]];
  Print["1. chirality: block trace - tr[g P_R S g P_R S ...] = ", Expand[a - b]];
  a0 = a; chir = -1; a = chainTr[vs, ts];
  Print["   R and L traces differ (gamma5-odd part present in the test string): ", ! (Expand[a0 - a] === 0)];
  b = Tr[Dot @@ Flatten[MapThread[{gm[[#1]], PL, lineSl[[#2]]} &, {vs, ts}], 1]];
  Print["   left-handed: ", Expand[a - b]]; chir = 1];
(* 2 *)
Module[{vv, lhs, rhs, n},
  Do[vv = Table[rv, n];
   lhs = Tr[g5 . (Dot @@ (sl /@ vv))];
   rhs = tr5[Table[vq[i], {i, n}]] /. eps4[a__] :> Det[(eta vv[[#[[1]]]]) & /@ {a}] /. sp[vq[i_], vq[j_]] :> vv[[i]] . (eta vv[[j]]);
   Print["2. tr5 with ", n, " gammas: explicit - formula = ", Simplify[lhs - rhs], "   (value ", lhs, ")"], {n, {4, 6, 8}}]];
(* 3 *)
pQ = {{1, {"p", "p"}}};
{o1, k1} = gen1[2, pQ];
{tF, tX} = two[2, pQ];
cs = -xi/eps; cf = (5 + xi)/6;
Print["3. two-point: one loop N = ", cl[fin1[o1]], ";  two loops: Feynman ", cl[fin2[tF]], ", (1-xi) coeff ", cl[fin2[tX]], ", sing CT ", cl[fin1[cs (2 o1 + k1)]], ", fin CT ", cl[fin1[cf k1]]];
Print["   N(xi) = ", Factor[Simplify[fin2[tF] + (1 - xi) fin2[tX] + fin1[cs (2 o1 + k1)] + fin1[cf k1]]], "     [target (17+5 xi)/48]"];
(* 4 *)
qedTr[vs_, ts_] := toG[ctr[trD[Riffle[vs, lineSym[[ts]]]]]];
Module[{F = <||>, X = <||>, ts, key},
  Do[ts = types2[seq]; key = idx4[ts];
   F[key] = Lookup[F, Key[key], 0] + qedTr[seq /. Thread[(ext /@ Range[2]) -> {Pq, Pq}] /. {"A" -> ix[1], "B" -> ix[1]}, ts];
   X[key] = Lookup[X, Key[key], 0] + qedTr[seq /. Thread[(ext /@ Range[2]) -> {Pq, Pq}] /. {"A" -> KLq, "B" -> KLq}, ts], {seq, seqs2[2]}];
  Print["4. QED two-point p.Pi.p (must vanish): Feynman ", (1/2) Total[KeyValueMap[int2[#2, Join[#1, {1}]] &, F]], "  (1-xi) ", (1/2) Total[KeyValueMap[int2[#2, Join[#1, {2}]] &, X]]]];
