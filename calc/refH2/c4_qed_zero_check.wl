(* Referee: premise check.  In QED (d-dimensional algebra = "NDR" up to the factor 1/2) the two-loop four-photon function at
   (p,-p,0,0) must vanish identically (a zero-momentum photon is a pure gauge), for any xi, with the same generator (orderings,
   routing, index bookkeeping, integrals) as used for BMHV.  Counterterm diagrams cancel trivially (Z1 = Z2). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "c0_generator.wl"}]];
lineSym = {Kq, KPq, Lq, LPq};
qedTr[vs_, ts_] := toG[ctr[trD[Riffle[vs, lineSym[[ts]]]]]];
qed2[next_, xv_] := Module[{seqs, F = <||>, X = <||>, ts, key},
   seqs = Prepend[#, "A"] & /@ Permutations[Join[{"B"}, ext /@ Range[next]]];
   Do[ts = types2[seq]; key = idx4[ts];
    F[key] = Lookup[F, Key[key], 0] + qedTr[seq /. Thread[(ext /@ Range[next]) -> xv] /. {"A" -> ix[1], "B" -> ix[1]}, ts];
    X[key] = Lookup[X, Key[key], 0] + qedTr[seq /. Thread[(ext /@ Range[next]) -> xv] /. {"A" -> KLq, "B" -> KLq}, ts],
    {seq, seqs}];
   {(1/2) Total[KeyValueMap[int2[#2, Join[#1, {1}]] &, F]], (1/2) Total[KeyValueMap[int2[#2, Join[#1, {2}]] &, X]]}];
t2 = qed2[2, {Pq, Pq}];
Print["QED two-point, p.Pi.p (must vanish): Feynman ", t2[[1]], "   (1-xi) ", t2[[2]]];
t4 = qed2[4, {Pq, Pq, Pq, Pq}];
Print["QED four-photon (p,-p,0,0), pppp projection (must vanish): Feynman ", t4[[1]], "   (1-xi) ", t4[[2]]];
t4b = qed2[4, {Pq, Pq, ix[8], ix[8]}];
Print["QED four-photon, p_mu p_nu g_{rho sigma} (must vanish): Feynman ", t4b[[1]], "   (1-xi) ", t4b[[2]]];
t4c = qed2[4, {ix[8], ix[8], ix[9], ix[9]}];
Print["QED four-photon, g_{mu nu} g_{rho sigma} (must vanish): Feynman ", t4c[[1]], "   (1-xi) ", t4c[[2]]];
