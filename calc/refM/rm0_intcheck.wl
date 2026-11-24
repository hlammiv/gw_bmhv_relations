(* Checks of the reused integral block. F[a1..a5] are series in eps (2 loops).
   1. known values: F[1,1,1,1,1] = 6 zeta3 + O(eps); F[1,1,1,1,0] = G1[1,1]^2
   2. right-triangle IBP rule (the code only uses the left one)
        (d-a3-a4-2a5) F = a3 (F[a3+1,a5-1] - F[a3+1,a1-1]) + a4 (F[a4+1,a5-1] - F[a4+1,a2-1])
   3. IBP d/dk.k (involves the external scale, -p^2=1):
        0 = (d-2a1-a2-a5) F - a2 (F[a1-1,a2+1] - F[a2+1]) - a5 (F[a1-1,a5+1] - F[a3-1,a5+1])
   4. IBP d/dk.(k+p):  0 = (d-a1-2a2-a5) F - a1 (F[a1+1,a2-1] - F[a1+1]) - a5 (F[a2-1,a5+1] - F[a4-1,a5+1])
   tested on index sets with positive, zero and negative entries. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "rm_int.wl"}]];
z[x_] := Normal[Series[x, {eps, 0, 1}]] // Simplify;
Print["F[1,1,1,1,1] = ", z[F[1, 1, 1, 1, 1]]];
Print["F[1,1,1,1,0] - G1^2 = ", z[F[1, 1, 1, 1, 0] - ser1[G1[1, 1]]^2]];
ibpR[{a1_, a2_, a3_, a4_, a5_}] := (d - a3 - a4 - 2 a5) F[a1, a2, a3, a4, a5] - a3 (F[a1, a2, a3 + 1, a4, a5 - 1] - F[a1 - 1, a2, a3 + 1, a4, a5]) - a4 (F[a1, a2, a3, a4 + 1, a5 - 1] - F[a1, a2 - 1, a3, a4 + 1, a5]);
ibpK[{a1_, a2_, a3_, a4_, a5_}] := (d - 2 a1 - a2 - a5) F[a1, a2, a3, a4, a5] - a2 (F[a1 - 1, a2 + 1, a3, a4, a5] - F[a1, a2 + 1, a3, a4, a5]) - a5 (F[a1 - 1, a2, a3, a4, a5 + 1] - F[a1, a2, a3 - 1, a4, a5 + 1]);
ibpKP[{a1_, a2_, a3_, a4_, a5_}] := (d - a1 - 2 a2 - a5) F[a1, a2, a3, a4, a5] - a1 (F[a1 + 1, a2 - 1, a3, a4, a5] - F[a1 + 1, a2, a3, a4, a5]) - a5 (F[a1, a2 - 1, a3, a4, a5 + 1] - F[a1, a2, a3, a4 - 1, a5 + 1]);
sets = {{1, 1, 1, 1, 1}, {2, 1, 1, 1, 1}, {1, 2, 1, 2, 1}, {1, 1, 2, 1, 2}, {2, 2, 1, 1, 1}, {1, 1, 1, 1, 2}, {1, 1, 1, 1, -1}, {2, 1, 1, 2, -2}, {1, 2, 2, 1, -1},
   {-1, 1, 1, 1, 1}, {-2, 2, 1, 1, 1}, {1, -1, 1, 1, 2}, {1, 1, -1, 1, 1}, {1, 1, 1, -2, 2}, {2, 1, 0, 1, 1}, {0, 1, 1, 1, 2}, {1, 1, 1, 0, 1}, {-1, 2, 1, 2, 2}, {2, -1, 2, 1, 1}, {1, 2, -2, 2, 1}, {3, 1, 1, -1, 1}, {1, 1, 2, 2, -3}, {-1, 2, -1, 2, 2}, {2, -1, 2, -1, 3}, {-1, 2, 2, -1, 2},{1,1,1,1,3},{2,2,2,2,1}};
chk[f_, name_] := Module[{r = (Normal[Series[f[#], {eps, 0, 0}]] // Simplify) & /@ sets}, Print[name, ": ", If[And @@ (# === 0 & /@ r), "all " <> ToString[Length[sets]] <> " identities hold through O(eps^0)", r]]];
chk[ibpR, "right-triangle rule"]; chk[ibpK, "d/dk.k"]; chk[ibpKP, "d/dk.(k+p)"];
