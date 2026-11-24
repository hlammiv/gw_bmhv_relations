Get[FileNameJoin[{DirectoryName[$InputFileName], "ref_engine.wl"}]];
Print["kite F(1,1,1,1,1) = ", Normal[Series[F[1, 1, 1, 1, 1], {eps, 0, 0}]], "   (6 Zeta[3] = ", 6 Zeta[3], ")"];
(* consistency tests of negative-index formulas: IBP-independent identities *)
(* (i) D5 = D1 + D3 + 2 k.l and symmetric integration: F(1,1,1,1,-1) computed two ways is the same routine; instead test
   momentum-shift identity: sum rule  k.p numerators.  Int over k of (D1 - D2 + 1)/(D1^a D2^b D5^c ...) vs symmetric relabelling *)
(* triangle rule must hold also when a3 or a4 is negative (rule is an identity for any a3,a4) *)
tri[a1_, a2_, a3_, a4_, a5_] := Normal[Series[(d - a1 - a2 - 2 a5) F[a1, a2, a3, a4, a5] - (a1 (F[a1 + 1, a2, a3, a4, a5 - 1] - F[a1 + 1, a2, a3 - 1, a4, a5]) +
       a2 (F[a1, a2 + 1, a3, a4, a5 - 1] - F[a1, a2 + 1, a3, a4 - 1, a5])), {eps, 0, 3}]];
Print["triangle rule with negative indices (must be 0): ", {tri[1, 1, -1, 1, 1], tri[2, 1, 1, -2, 1], tri[1, 2, -1, 2, 2], tri[1, 1, 1, 1, -1], tri[2, 1, 1, 2, -2], tri[1,1,-1,2,1]}];
(* second IBP (derivative w.r.t. l acting with (l-k)) : (d - a3 - a4 - 2 a5) F = a3 3+(5- - 1-) + a4 4+(5- - 2-) *)
tri2[a1_, a2_, a3_, a4_, a5_] := Normal[Series[(d - a3 - a4 - 2 a5) F[a1, a2, a3, a4, a5] - (a3 (F[a1, a2, a3 + 1, a4, a5 - 1] - F[a1 - 1, a2, a3 + 1, a4, a5]) +
       a4 (F[a1, a2, a3, a4 + 1, a5 - 1] - F[a1, a2 - 1, a3, a4 + 1, a5])), {eps, 0, 3}]];
Print["l-triangle rule (independent of the recursion used; must be 0): ", {tri2[1, 1, 1, 1, 1], tri2[2, 1, 1, 1, 1], tri2[1, 2, 2, 1, 1], tri2[1, 1, 1, 1, 2], tri2[-1, 1, 1, 1, 1], tri2[1, -1, 2, 1, 1], tri2[1, 1, 2, 2, -1], tri2[2,2,1,1,2]}];
(* another IBP: d/dk . k :  (d - 2a1 - a2 - a5) F = a2 2+(1- - P)F + a5 5+(1- - 3-)F,  with P = D(p)= -p^2 = 1: (k+p)^2 - k^2 - p^2... *)
ibp3[a1_, a2_, a3_, a4_, a5_] := Normal[Series[(d - 2 a1 - a2 - a5) F[a1, a2, a3, a4, a5] - (a2 (F[a1 - 1, a2 + 1, a3, a4, a5] - F[a1, a2 + 1, a3, a4, a5]) +
       a5 (F[a1 - 1, a2, a3, a4, a5 + 1] - F[a1, a2, a3 - 1, a4, a5 + 1])), {eps, 0, 3}]];
Print["d/dk.k IBP (must be 0): ", {ibp3[1, 1, 1, 1, 1], ibp3[2, 1, 1, 1, 1], ibp3[1, 1, 2, 1, 2], ibp3[1, 2, 1, -1, 1], ibp3[1, 1, 1, 2, -1], ibp3[-1, 2, 1, 1, 1]}];
Print["avg checks: <a> = ", avg[1, 0, 0], "  <a^2> = ", avg[2, 0, 0], "  <b^2> = ", avg[0, 2, 0], "  <ac> = ", avg[1, 0, 1]];
Print["avg at N=3 must be identity: ", {avg[2, 1, 0], avg[1, 1, 1], avg[0, 2, 1]} /. NN -> 3];
