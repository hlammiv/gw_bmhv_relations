(* Referee, Track L: cross-checks.
   (a) Path X: explicit 4x4 Dirac matrices with the full chiral projector (no "gamma5-even part = 1/2 trace" assumption),
       frame evaluation of the gluon tensors, for the two classes with an odd number of fermion vertices:
       gluon self-energy class (ii) (triangle + three-gluon vertex) and the three-gluon diagram of the fermion self-energy.
       The gamma5-odd part (P_R minus P_L) is printed separately: it vanishes at the integrand level.
   (b) One-loop fermion-loop three-gluon function at (p,-p,0), NDR and BMHV, normalised by its own pole (= 2/(3 eps) x tree). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "refL_engine.wl"}]];
m = mu[1]; n = mu[2]; ga = mu[5]; de = mu[6]; rh = mu[8]; b1 = mu[11]; b2 = mu[12]; b3 = mu[13];
tr[ms__] := Tr[Dot[ms]];
(* ---- (ii) ---- *)
tens[pj_] := con[If[pj === "G", d4[m, n], d4[m, pq] d4[n, pq]] v3[{m, pq}, {ga, -lq - pq}, {de, lq}] d4[ga, b2] d4[de, b3]];
numii[pj_, Pr_] := Module[{W = tens[pj]},
   Expand[Sum[eta[[c1]] eta[[c2]] eta[[c3]] comp[W, {2 -> c1, 12 -> c2, 13 -> c3}] tr[gm[[c1]], sl[kf + pf], gm[[c2]], sl[kf - lf], gm[[c3]], sl[kf], Pr], {c1, 4}, {c2, 4}, {c3, 4}]]];
Do[nR[pj] = numii[pj, PR]; nL[pj] = numii[pj, PL], {pj, {"G", "Q"}}];
Print["(ii): gamma5-odd part of the frame numerator (P_R - P_L), projections G, Q: ", Expand[nR["G"] - nL["G"]], ", ", Expand[nR["Q"] - nL["Q"]]];
ii = TNser[-int2[toInvX[nR["G"]], {1, 1, 1, 1, 1}], -int2[toInvX[nR["Q"]], {1, 1, 1, 1, 1}], 4];
Print["(ii) BMHV, path X:  T = ", out2[ii[[1]]], "    N = ", out2[ii[[2]]]];
Print["   path C / author:  T = -1/(18 eps^2) + (107/108 + Lp/9)/eps - 107 Lp/54 - Lp^2/9 + (2581 + 3 Pi^2)/324,  N = -1/(6 eps^2) + (-73/36 + Lp/3)/eps + 73 Lp/18 - Lp^2/3 + (-1145 + 3 Pi^2)/108"];
(* ---- fermion three-gluon diagram ---- *)
W3 = con[v3[{mu[21], lq}, {mu[22], kq - lq}, {mu[23], -kq}] d4[mu[21], b1] d4[mu[22], b2] d4[mu[23], b3]];
numT[Pr_] := Expand[Sum[eta[[c1]] eta[[c2]] eta[[c3]] comp[W3, {11 -> c1, 12 -> c2, 13 -> c3}] tr[sl[pf], gm[[c1]], sl[lf + pf], gm[[c2]], sl[kf + pf], gm[[c3]], Pr], {c1, 4}, {c2, 4}, {c3, 4}]];
tR = numT[PR]; tL = numT[PL];
Print["T3: tr[pslash string P_R] - tr[pslash string P_L] in the frame: ", Expand[tR - tL]];
Print["T3 BMHV, path X: s = ", out2[-(1/2) int2[toInvX[-tR/2], {1, 1, 1, 1, 1}]], "     [path C / author: 3/(2 eps^2) + (33/4 - 3 Lp)/eps - 33 Lp/2 + 3 Lp^2 + (259 - 2 Pi^2)/8 - 6 z3]"];
(* ---- (b) three-gluon function ---- *)
three[sc_] := Module[{h = If[sc === "B", d4, dD], L3, pjs, vals, gen, eqs, c1, c2, c3, c4},
   L3 = trS[{m, kq, n, kq + pq, rh, kq + pq}, h]/2;
   pjs = {h[m, n] h[rh, pq], h[n, rh] h[m, pq], h[rh, m] h[n, pq], h[m, pq] h[n, pq] h[rh, pq]};
   vals = Table[I1[pj L3, {1, 2}], {pj, pjs}];
   gen = c1 h[m, n] h[rh, pq] + c2 h[n, rh] h[m, pq] + c3 h[rh, m] h[n, pq] - c4 h[m, pq] h[n, pq] h[rh, pq];     (* c4 p p p / p^2, p^2 = -1 *)
   eqs = Table[con[pj gen] /. {d4[pq, pq] -> -1, dD[pq, pq] -> -1}, {pj, pjs}];
   fin1[#, 0] & /@ (Together[Inverse[Table[Coefficient[e, c], {e, eqs}, {c, {c1, c2, c3, c4}}]]] . vals)];
vN = three["N"]; vB = three["B"];
kap = Coefficient[vN[[1]], eps, -1]/(4/3);
Print["three-gluon function, (c1,c2,c3,c4), tree (2,-1,-1,0); normalisation kappa = ", kap];
Print["   NDR:  ", cl /@ (vN/kap)]; Print["   BMHV: ", cl /@ (vB/kap)]; Print["   BMHV - NDR = ", Simplify[(vB - vN)/kap], "  = (2/3) x tree;  with the finite counterterm (1/6) S_GGG: ", Simplify[(vB - vN)/kap + {2, -1, -1, 0}/6]];
