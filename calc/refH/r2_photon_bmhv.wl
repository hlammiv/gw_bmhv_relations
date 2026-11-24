(* Referee: two-loop BMHV photon self-energy of chiral QED at phat=0 with one-loop counterterm insertions, computed directly
   (explicit 4x4 matrices incl. P_R, O(d-1) averaging, negative-index integrals).
   Pi^{mu nu} = A gbar^{mu nu} + B pbar^mu pbar^nu,  units i e^4 Tr(Y^4)/(256 pi^4),  -p^2 = 1 (so pbar^2 = -1).
   Non-transversality: p_mu p_nu Pi^{mu nu} = pp (A + B pp) = N pp^2  =>  N = Q/pp^2 = Q.   T = -A/pp = A. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "ref_engine.wl"}]];
K = sl[kf]; L = sl[lf]; KP = sl[kf + pf]; LP = sl[lf + pf]; PS = sl[pf];
kb2 = kf . (eta kf); qb2 = (kf + pf) . (eta (kf + pf));
tr[ms__] := Tr[Dot[ms]];
(* contraction of the internal photon index rho (barred only, vertices are gammabar) *)
loopV[m_, n_] := Sum[eta[[rho]] tr[m, K, gm[[rho]], L, n, LP, gm[[rho]], KP, PR], {rho, 4}];
loopSa[m_, n_] := Sum[eta[[rho]] tr[m, K, gm[[rho]], L, gm[[rho]], K, n, KP, PR], {rho, 4}];
loopSb[m_, n_] := Sum[eta[[rho]] tr[m, K, n, KP, gm[[rho]], LP, gm[[rho]], KP, PR], {rho, 4}];
loop1[m_, n_] := tr[m, K, n, KP, PR];
prG[f_] := Sum[eta[[mu]] f[gm[[mu]], gm[[mu]]], {mu, 4}];
prQ[f_] := f[PS, PS];
Do[
  nV = toInvariants[pj[loopV]]; nSa = toInvariants[pj[loopSa]]; nSb = toInvariants[pj[loopSb]];
  two[pj] = int2[nV, {1, 1, 1, 1, 1}] + int2[nSa, {2, 1, 1, 0, 1}] + int2[nSb, {1, 2, 0, 1, 1}];
  one[pj] = -int1[toInvariants[pj[loop1]], {1, 1}];
  onek[pj] = -int1[toInvariants[pj[loop1] kb2], {2, 1}];      (* kinetic CT on line k: factor c kbar^2/D1 *)
  onekp[pj] = -int1[toInvariants[pj[loop1] qb2], {1, 2}];
  ctS[pj] = (-1/eps) (2 one[pj] + onek[pj] + onekp[pj]);      (* S_sct^1: vertex CTs (2x) + kinetic CT on either line, xi=1 *)
  ctF[pj] = onek[pj] + onekp[pj],                             (* S_fct^1: (5+xi)/6 = 1 kinetic only *)
  {pj, {prG, prQ}}];
(* G = 4A + B pp = 4A - B ; Q = A pp + B pp^2 = -A + B *)
AB[G_, Q_] := {(G + Q)/3, (G + 4 Q)/3};
show[name_, G_, Q_] := Module[{A, B}, {A, B} = AB[G, Q];
   Print[name, ":  N = ", cl[Q], "    T = A = ", cl[A], "   B = ", cl[B]]; {Q, A}];
Print["one-loop BMHV: Q (non-transverse, expect -1/6*2*(-1)... see report) = ", cl[fin1[one[prQ]]], "   A = ", cl[fin1[AB[one[prG], one[prQ]][[1]]]]];
g = show["genuine two-loop ", fin2[two[prG]], fin2[two[prQ]]];
s = show["singular fermion CT", fin1[ctS[prG]], fin1[ctS[prQ]]];
f = show["finite fermion CT  ", fin1[ctF[prG]], fin1[ctF[prQ]]];
tot = g + s + f;
Print["TOTAL:  N = ", cl[tot[[1]]], "   T_BMHV = ", cl[tot[[2]]]];
Print["author: N pieces 1/8, -1/3, 2/3, total 11/24; T_BMHV = 2/(3 eps) + 673/72 - 8 z3 - 2 Lp;  paper: N = 11/24 (11/8 /3), T const printed 673/23 /3"];
{Tq, s4, s2} = Get[FileNameJoin[{DirectoryName[$InputFileName], "r1_saved.m"}]];
Tndr = fin2[Tq/2 + O[eps]^3];
Print["T_NDR = T_QED/2 = ", cl[Tndr], "    T_NDR - T_BMHV = ", cl[Tndr - tot[[2]]]];
Print["673/24 vs 673/23:  3*(T const) = ", 3 (tot[[2]] /. {eps -> Infinity, Lp -> 0, z3 -> 0})];
(* ---- general xi (target: 2312.11291 Eq:Sfct_2-Loop, coefficient (5 xi+17)/48 * 1/2 of Abar dbar^2 Abar, i.e. N(xi) = (5 xi+17)/48) ----
   photon propagator  i [g^{rs} + (1-xi) q^r q^s / D5] / D5,  q = k-l ;  CTs: S_sct^1 fermion terms ~ xi, S_fct^1 ~ (5+xi)/6 *)
KLs = sl[kf - lf];
gV[m_, n_] := tr[m, K, KLs, L, n, LP, KLs, KP, PR];
gSa[m_, n_] := tr[m, K, KLs, L, KLs, K, n, KP, PR];
gSb[m_, n_] := tr[m, K, n, KP, KLs, LP, KLs, KP, PR];
Do[
  twoxi[pj] = int2[toInvariants[pj[gV]], {1, 1, 1, 1, 2}] + int2[toInvariants[pj[gSa]], {2, 1, 1, 0, 2}] + int2[toInvariants[pj[gSb]], {1, 2, 0, 1, 2}],
  {pj, {prG, prQ}}];
gx = show["genuine two-loop, coefficient of (1-xi)", fin2[twoxi[prG]], fin2[twoxi[prQ]]];
Nxi = Simplify[g[[1]] + (1 - xi) gx[[1]] + xi s[[1]] + (5 + xi)/6 f[[1]]];
Print["N(xi) = ", Nxi, "    2312.11291: (5 xi + 17)/48 ;  difference = ", Simplify[Nxi - (5 xi + 17)/48]];
Txi = cl[Simplify[g[[2]] + (1 - xi) gx[[2]] + xi s[[2]] + (5 + xi)/6 f[[2]]]];
Print["T_BMHV(xi) = ", Txi, "    (pole: 2312.11291 Eq:Ssct_2-Loop  (2/3)(2+xi)/3 /eps)"];
