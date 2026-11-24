(* Referee Track M, validation of the referee's own chain (no Track M target used). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "rm_alg.wl"}]];
t0 = AbsoluteTime[];
(* 1. Clifford algebra, gamma5 *)
Print["1. {g^mu,g^nu} = 2 eta: ", And @@ Flatten[Table[gm6[[i]] . gm6[[j]] + gm6[[j]] . gm6[[i]] == 2 If[i == j, eta6[[i]], 0] id8, {i, 6}, {j, 6}]],
  ";  {g5,gbar}=0: ", And @@ Table[g5 . gm6[[i]] + gm6[[i]] . g5 == 0 id8, {i, 4}], ";  [g5,ghat]=0: ", And @@ Table[g5 . gm6[[i]] == gm6[[i]] . g5, {i, 5, 6}],
  ";  tr[g5 g0 g1 g2 g3] = ", tr4[g5 . gm6[[1]] . gm6[[2]] . gm6[[3]] . gm6[[4]]], " (convention -4 I)"];
(* 2. averaging: N=3 must be trivial; compare with brute-force Gaussian-free check at integer N via explicit component integrals is replaced by
      comparison against an independent closed form for low orders: <a> = 3A/N, <a^2> = 15 A^2/(N(N+2)), <b> = 3B/N, <a c> = (3(3N+... ) *)
Print["2. avgR at N=3: ", Table[Simplify[(avgR[i, j, m] /. NN -> 3) - AA^i BB^j CC^m], {i, 0, 2}, {j, 0, 2}, {m, 0, 2}] // Flatten // Union];
Print["   avgR[1,0,0], avgR[0,1,0], avgR[2,0,0] = ", {avgR[1, 0, 0], avgR[0, 1, 0], avgR[2, 0, 0]}];
Print["   <a c> = ", Factor[avgR[1, 0, 1]], "   "];
(* independent closed form for <ac>, <b^2> from the isotropic 4-tensor: <kT_i kT_j lT_k lT_l> = al dij dkl + be (dik djl + dil djk),
   al N^2 + 2 be N = A C, al N + be N(N+1) = B^2  => contraction with Pi_ij Pi_kl : 9 al + 6 be ; with Pi_ik Pi_jl: 3 al + 12 be *)
Module[{al, be, sol}, sol = First[Solve[{al NN^2 + 2 be NN == AA CC, al NN + be NN (NN + 1) == BB^2}, {al, be}]];
  Print["   <ac> - tensor formula: ", Simplify[avgR[1, 0, 1] - (9 al + 6 be /. sol)], ";  <b^2> - tensor formula: ", Simplify[avgR[0, 2, 0] - (3 al + 12 be /. sol)]]];
(* 3. gamma5-even two-loop benchmark: BMHV photon two-point function p.Pi.p; published N(xi) = (17+5 xi)/48 (2312.11291), one loop -1/3 *)
pQ = {{1, {"p", "p"}}};
{oL, kL} = bmhv1[2, pQ];
{tF, tX} = bmhv2[2, pQ];
cs = -xi/eps; cf = (5 + xi)/6;
Print["3. BMHV two-point: one loop ", cl[fin1[oL]], ";  two-loop Feynman ", cl[fin2[tF]], ", (1-xi) coeff ", cl[fin2[tX]], ", sing CT ", cl[fin1[cs (2 oL + kL)]], ", fin CT ", cl[fin1[cf kL]]];
Print["   total = ", Factor[Simplify[fin2[tF] + (1 - xi) fin2[tX] + fin1[cs (2 oL + kL)] + fin1[cf kL]]], "    [published (17+5 xi)/48]"];
(* 4. d-dimensional (QED-like) two-point function is transverse: uses the spectator-direction contraction *)
Module[{F = <||>, X = <||>, ts, key, deg, vs},
  Do[ts = ltypes[seq]; key = cnt[ts]; vs = assign[seq, {"p", "p"}];
   deg = 2 (Position[vs, "B"][[1, 1]] - 1) - 1;
   F[key] = Lookup[F, Key[key], 0] + Expand[Sum[eta6[[al + 1]] tr4[mdot[Riffle[vN /@ (vs /. {"A" -> al, "B" -> al}), sl /@ lineMom[[ts]]]]], {al, 0, 5}] + (d - 6) (-1)^deg tr4[mdot[Riffle[vN /@ (vs /. {"A" -> "one", "B" -> "one"}), sl /@ lineMom[[ts]]]]]];
   X[key] = Lookup[X, Key[key], 0] + Expand[tr4[mdot[Riffle[vN /@ (vs /. {"A" -> "r", "B" -> "r"}), sl /@ lineMom[[ts]]]]]], {seq, ord2[2]}];
  Print["4. QED p.Pi.p at two loops (must vanish): Feynman ", Simplify[Normal[(1/2) Total[KeyValueMap[int2[toInvariantsR[#2, "hat"], Join[#1, {1}]] &, F]]]], ",  gauge ", Simplify[Normal[(1/2) Total[KeyValueMap[int2[toInvariantsR[#2, "hat"], Join[#1, {2}]] &, X]]]]]];
Print["time ", Round[AbsoluteTime[] - t0], " s"];
