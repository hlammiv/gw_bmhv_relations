(* Referee validation (not a target of Track H): two-loop QED photon self-energy incl. finite part, and two-loop QED/NDR
   fermion self-energy in Feynman gauge.  d-dimensional symbolic traces.  Units: i e^4/(256 pi^4), -p^2=1 restored via Lp. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "ref_engine.wl"}]];
r = ix[1]; s = ix[2];
(* photon *)
nG[l_] := toG[ctr[trD[l /. {mu -> ix[8], nu -> ix[8]}]]];
nQ[l_] := toG[ctr[trD[l /. {mu -> Pq, nu -> Pq}]]];
Do[
  tV[pj] = int2[pj[{mu, Kq, r, Lq, nu, LPq, r, KPq}], {1, 1, 1, 1, 1}];
  tSa[pj] = int2[pj[{mu, Kq, r, Lq, r, Kq, nu, KPq}], {2, 1, 1, 0, 1}];
  tSb[pj] = int2[pj[{mu, Kq, nu, KPq, r, LPq, r, KPq}], {1, 2, 0, 1, 1}];
  one[pj] = -int1[pj[{mu, Kq, nu, KPq}], {1, 1}],
  {pj, {nG, nQ}}];
Print["QED one-loop:  G = ", cl[fin1[one[nG]]], "   Q = ", cl[fin1[one[nQ], 2]]];
Print["QED two-loop:  p_mu p_nu Pi^{mu nu} (series, must be 0 to the computed order) = ", tV[nQ] + tSa[nQ] + tSb[nQ]];
(* Pi = T (p p - p^2 g):  g.Pi = T p^2 (1-d) = T (d-1) at p^2=-1 *)
Tqed = (tV[nG] + tSa[nG] + tSb[nG])/(d - 1);
Print["QED two-loop T = ", cl[fin2[Tqed]], "      literature: 2/eps + 4 (55/12 - 4 z3) - 4 Lp = 2/eps + 55/3 - 16 z3 - 4 Lp"];
(* fermion self energy: I = i s pslash *)
sN[l_] := toG[ctr[trD[Join[{Pq}, l]]]]/(4 pp);
I1 = -int1[sN[{r, KPq, r}], {1, 1}];
IR = int2[sN[{r, KPq, s, LPq, s, KPq, r}], {1, 2, 0, 1, 1}];
IC = int2[sN[{s, mLq, r, KLq, s, KPq, r}], {1, 1, 1, 1, 1}];
IVP = int2[toG[ctr[trD[{Pq, r, KPq, s}] (-1) trD[{r, Lq, s, LKq}]]]/(4 pp), {2, 1, 1, 0, 1}];
(* photon CT (Dirac loop, charge 1): K = -(4/(3 eps)) (k k - k^2 g); line g/D1 -> -K/D1^2 *)
IP = -int1[(4/3) (sN[{Kq, KPq, Kq}] - kk sN[{r, KPq, r}]), {2, 1}];
Print["QED one-loop s = ", cl[fin1[I1]], "   (Feynman gauge: 1/eps + 1 - Lp)"];
s4 = fin2[IR + IC] + fin1[(-1/eps) (2 - 1) I1];
s2 = fin2[IVP] + fin1[IP/eps];
Print["QED two-loop s, Y^4 (subrenormalised): ", cl[s4], "     paper QED line: -(3/(4 eps) + 1/(2 eps^2))"];
Print["QED two-loop s, Y^2 TrY^2 (Dirac loop): ", cl[s2], "     paper QED line: -1/eps"];
Print["   genuine two-loop only: Y^4 ", cl[fin2[IR + IC]], "    Y^2TrY^2 ", cl[fin2[IVP]]];
Save[FileNameJoin[{DirectoryName[$InputFileName], "r1_saved.m"}], {Tqed}];
Put[{Normal[Tqed], s4, s2}, FileNameJoin[{DirectoryName[$InputFileName], "r1_saved.m"}]];
