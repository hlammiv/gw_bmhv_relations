(* Referee, Track L: two convention tests in BMHV.
   (a) Does the non-transverse part N of the C_A S_2 gauge two-point function depend on the BRST-invariant part of the ONE-LOOP finite
       counterterm?  Insert delta * (Sbar_GG + Sbar_GGG) (four-dimensional F^2) in the one-loop Yang-Mills diagrams.
   (b) 2004.14398 Eq.(FiniteCT1Loop) writes the fermion term with S_{psibar psi} (both chiralities); 2504.06080 / 2610.38618 / the author's
       code use psibar i dbar-slash P_R psi.  Between two chiral vertices the two give  qbar^2 qbarslash  and  (qbar^2 - qhat^2) qbarslash. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "refL_engine.wl"}]];
m = mu[1]; n = mu[2]; al = mu[3]; be = mu[4]; be2 = mu[7]; r = mu[8];
VA = v3[{m, pq}, {al, kq}, {be, -kq - pq}]; q = kq + pq;
tr2 = -d4[q, q] d4[be, be2] + d4[be, q] d4[be2, q];
Do[ext = If[pj === "G", d4[m, n], d4[m, pq] d4[n, pq]];
  a2[pj] = I1[ext con[VA v3[{n, -pq}, {al, -kq}, {be2, kq + pq}]] tr2, {1, 2}];
  a3[pj] = -I1[ext VA v3[{n, -pq}, {al, -kq}, {be, kq + pq}, d4], {1, 1}], {pj, {"G", "Q"}}];
x2 = TNser[a2["G"], a2["Q"], 4]; x3 = TNser[a3["G"], a3["Q"], 4];
Print["(a) per unit delta:  two-point insertion: T = ", out1[x2[[1]]], "  N = ", out1[x2[[2]]], ";   three-gluon insertion: T = ", out1[x3[[1]]], "  N = ", out1[x3[[2]]]];
Print["    sum: T = ", out1[x2[[1]] + x3[[1]]], "   N = ", out1[x2[[2]] + x3[[2]]], "    (N = 0: the non-transverse part of the two-loop function does not depend on the invariant part of the one-loop finite counterterm; T does)"];
S[list_] := -trS[Join[{pq}, list], d4]/4;
sq = -I1[S[{r, -kq, r}] d4[kq, kq], {2, 1}]; sh = -I1[S[{r, -kq, r}] (-(dD[kq, kq] - d4[kq, kq])), {2, 1}];
Print["(b) one-loop diagram with the finite kinetic counterterm (coefficient 1): P_R only: ", out1[sq], ";   extra from a sterile P_L part: ", out1[sh]];
