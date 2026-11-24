(* Referee: two-loop fermion sector of BMHV chiral QED, Feynman gauge, phat=0, computed WITHOUT the author's defect identity:
   the amputated vertex V^mu(p,p) at zero photon momentum is computed diagram by diagram (photon attached to every open
   fermion line, plus all one-loop counterterm diagrams), and the self-energy I(p) = i s pbarslash P_R separately.
     V^mu/(e Y) = i [xV gammabar^mu + yV pbar^mu pbarslash/pbar^2] P_R,   dI/dpbar_mu = i [s gammabar^mu + 2 s' pbar^mu pbarslash] P_R
     X = V/(eY) - dI/dp :  x = xV - s,  y = yV - 2 pbar^2 s'.
   Units a^2 = (e^2/16 pi^2)^2; charge structures Y^4 and Y^2 Tr Y^2 (relative to tree).  -p^2 = 1. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "ref_engine.wl"}]];
qv = kf + pf; lqv = lf + pf; klv = kf - lf;
Q = sl[qv]; LQ = sl[lqv]; KL = sl[klv]; mL = sl[-lf]; Lm = sl[lf]; LmK = sl[lf - kf]; PS = sl[pf]; Km = sl[kf];
kb2 = kf . (eta kf); qb2 = qv . (eta qv);
tr[ms__] := Tr[Dot[ms]];
gb[r_] := gm[[r]]; 
c2[f_] := Sum[eta[[r]] eta[[s]] f[r, s], {r, 4}, {s, 4}];     (* contract two internal photon indices *)
c1[f_] := Sum[eta[[r]] f[r], {r, 4}];
(* projections of an open string M^mu(vertex matrix): G = sum_mu eta tr[g_mu M(g_mu) PR] = 8x+2y ; Qp = tr[pslash M(pslash) PR] = 2 pp (x+y) = -2(x+y) *)
xy[G_, Qp_] := Module[{x, y}, {x, y} /. First[Solve[{G == 8 x + 2 y, Qp == -2 (x + y)}, {x, y}]]];
PG[f_] := Sum[eta[[m]] f[gm[[m]], gm[[m]]], {m, 4}];   (* f[proj, vertexmatrix] *)
PQ[f_] := f[PS, PS];
(* strings; first argument pr = projecting matrix, v = vertex matrix (gammabar^mu or pslash) *)
(* --- one loop --- *)
se1[pr_] := c1[tr[pr, gb[#], Q, gb[#], PR] &];
vx1[pr_, v_] := c1[tr[pr, gb[#], Q, v, Q, gb[#], PR] &];
(* --- rainbow --- *)
seR[pr_] := c2[tr[pr, gb[#1], Q, gb[#2], LQ, gb[#2], Q, gb[#1], PR] &];
vR1[pr_, v_] := c2[tr[pr, gb[#1], Q, v, Q, gb[#2], LQ, gb[#2], Q, gb[#1], PR] &];
vR2[pr_, v_] := c2[tr[pr, gb[#1], Q, gb[#2], LQ, v, LQ, gb[#2], Q, gb[#1], PR] &];
vR3[pr_, v_] := c2[tr[pr, gb[#1], Q, gb[#2], LQ, gb[#2], Q, v, Q, gb[#1], PR] &];
(* --- crossed: lines -l (D3), k-l (D5), k+p (D2); photons k (D1), l+p (D4) --- *)
seC[pr_] := c2[tr[pr, gb[#2], mL, gb[#1], KL, gb[#2], Q, gb[#1], PR] &];
vC1[pr_, v_] := c2[tr[pr, gb[#2], mL, v, mL, gb[#1], KL, gb[#2], Q, gb[#1], PR] &];
vC2[pr_, v_] := c2[tr[pr, gb[#2], mL, gb[#1], KL, v, KL, gb[#2], Q, gb[#1], PR] &];
vC3[pr_, v_] := c2[tr[pr, gb[#2], mL, gb[#1], KL, gb[#2], Q, v, Q, gb[#1], PR] &];
(* --- vacuum polarisation insertion: two photons k (D1^2), loop l (D3), l-k (D5), closed loop: (-1) tr[... PR] --- *)
seVP[pr_] := c2[tr[pr, gb[#1], Q, gb[#2], PR] (-1) tr[gb[#1], LmK, gb[#2], Lm, PR] &];
vVP[pr_, v_] := c2[tr[pr, gb[#1], Q, v, Q, gb[#2], PR] (-1) tr[gb[#1], LmK, gb[#2], Lm, PR] &];
(* --- photon counterterm on the photon line: g^{rs}/D1 -> -K^{rs}/D1^2 ---
   K_sing = -(2/(3 eps)) (kb^r kb^s - kb^2 g^{rs}),  K_evan = +(1/(3 eps)) khat^2 g^{rs},  K_fin = (1/3) kb^2 g^{rs} *)
kslashK[f_] := f[Km, Km];
sePtr[pr_] := (2/3) (tr[pr, Km, Q, Km, PR] - kb2 se1[pr]);          (* times 1/eps *)
vPtr[pr_, v_] := (2/3) (tr[pr, Km, Q, v, Q, Km, PR] - kb2 vx1[pr, v]);
sePev[pr_] := -(1/3) khat2 se1[pr];                                   (* times 1/eps *)
vPev[pr_, v_] := -(1/3) khat2 vx1[pr, v];
sePfi[pr_] := -(1/3) kb2 se1[pr];
vPfi[pr_, v_] := -(1/3) kb2 vx1[pr, v];

sOf[f_] := -toInvariants[f[PS]]/2;
(* self-energies (series, -p^2=1) *)
s1 = -int1[sOf[se1], {1, 1}];
s1q = -int1[sOf[se1[#] qb2 &], {1, 2}];                 (* kinetic CT on the line: times c_k *)
sR = int2[sOf[seR], {1, 2, 0, 1, 1}]; sC = int2[sOf[seC], {1, 1, 1, 1, 1}]; sVP = int2[sOf[seVP], {2, 1, 1, 0, 1}];
sPtr = -int1[sOf[sePtr], {2, 1}]; sPev = -int1[sOf[sePev], {2, 1}]; sPfi = -int1[sOf[sePfi], {2, 1}];
(* vertices *)
vint2[f_, a_] := {int2[toInvariants[PG[f]], a], int2[toInvariants[PQ[f]], a]};
vint1[f_, a_] := {-int1[toInvariants[PG[f]], a], -int1[toInvariants[PQ[f]], a]};
v1 = vint1[vx1, {1, 2}];
v1q = vint1[vx1[#1, #2] qb2 &, {1, 3}];                 (* kinetic CT next to the photon vertex: 2 placements, times c_k *)
vR = vint2[vR1, {1, 3, 0, 1, 1}] + vint2[vR2, {1, 2, 0, 2, 1}] + vint2[vR3, {1, 3, 0, 1, 1}];
vC = vint2[vC1, {1, 1, 2, 1, 1}] + vint2[vC2, {1, 1, 1, 1, 2}] + vint2[vC3, {1, 2, 1, 1, 1}];
vVPi = vint2[vVP, {2, 2, 1, 0, 1}];
vPtrI = vint1[vPtr, {2, 2}]; vPevI = vint1[vPev, {2, 2}]; vPfiI = vint1[vPfi, {2, 2}];

cv = -1/eps; ck = -1/eps + 1;
(* X from vertex {G,Q} series and self-energy series s; nl = loops carrying the (-p^2)^(-nl eps) factor *)
(* note: s ~ (-p^2)^(-n eps): p^2 ds/dp^2 = -n eps s ; y_I = 2 pbar^2 s' = -2 n eps s *)
X2[v_, s_] := xy[fin2[v[[1]]], fin2[v[[2]]]] - {fin2[s], fin2[-4 eps s]};
X1[v_, s_, c_] := xy[fin1[c v[[1]]], fin1[c v[[2]]]] - {fin1[c s], fin1[-2 eps c s]};
sh[n_, v_] := (Print[n, ":  x = ", cl[v[[1]]], "    y = ", cl[v[[2]]]]; v);
Print["one loop: s = ", cl[fin1[s1]], "   {xV,yV} = ", cl /@ xy[fin1[v1[[1]]], fin1[v1[[2]]]], "   X^(1) = ", cl /@ X1[v1, s1, 1], "   (expect x=(5+xi)/6=1)"];
Print["---- Y^4: direct vertex minus derivative of self-energy ----"];
xR = sh["rainbow ", X2[vR, sR]];
xC = sh["crossed ", X2[vC, sC]];
(* CT: vertex: 3 c_v V1 (two internal vertex CTs + CT vertex as external-photon vertex) + 2 c_k V1q ; self-energy: 2 c_v s1 + c_k s1q *)
xCT = sh["all one-loop CT diagrams", xy[fin1[3 cv v1[[1]] + 2 ck v1q[[1]]], fin1[3 cv v1[[2]] + 2 ck v1q[[2]]]] - {fin1[2 cv s1 + ck s1q], fin1[-2 eps (2 cv s1 + ck s1q)]}];
tot4 = xR + xC + xCT;
Print["TOTAL Y^4:  x = ", cl[tot4[[1]]], "   y = ", cl[tot4[[2]]], "      paper eq:DivWard3/FiniteWard3: -5/(6 eps) - 127/36"];
Print["   vertex alone (paper: -(17/(12 eps)+1/(2 eps^2)) div; fin -145/72 - 3/2 Lp):  xV = ",
  cl[(xy[fin2[(vR + vC)[[1]]], fin2[(vR + vC)[[2]]]] + xy[fin1[3 cv v1[[1]] + 2 ck v1q[[1]]], fin1[3 cv v1[[2]] + 2 ck v1q[[2]]]])[[1]]]];
sB4 = fin2[sR + sC] + fin1[2 cv s1 + ck s1q];
Print["   self-energy alone (paper: -(7/(12 eps)+1/(2 eps^2)) div; fin 109/72 - 3/2 Lp):  s_B = ", cl[sB4]];
Print["---- Y^2 Tr Y^2 ----"];
xVP = sh["vac.pol. insertion", X2[vVPi, sVP]];
xP = sh["photon CTs (sing 4d, sing evan, fin)", X1[vPtrI, sPtr, 1/eps] + X1[vPevI, sPev, 1/eps] + X1[vPfiI, sPfi, 1]];
tot2 = xVP + xP;
Print["TOTAL Y^2 TrY^2:  x = ", cl[tot2[[1]]], "   y = ", cl[tot2[[2]]], "      paper: +2/(9 eps) + 1/27"];
sB2 = fin2[sVP] + fin1[(sPtr + sPev)/eps + sPfi];
Print["   self-energy alone (paper: -1/(9 eps); fin -62/27 + Lp):  s_B = ", cl[sB2]];
Print["   vertex alone (paper: +1/(9 eps); fin -61/27 + Lp):  xV = ", cl[tot2[[1]] + sB2]];
(* NDR comparison *)
{Tq, s4N, s2N} = Get[FileNameJoin[{DirectoryName[$InputFileName], "r1_saved.m"}]];
s1B = fin1[s1] - 1/eps + 1; s1N = 1 - Lp;
Print["---- z_psi ----"];
Print["one loop renormalised: s_B^R = ", cl[s1B], "   s_N^R = 1 - Lp,   z1 = ", z1 = Simplify[s1B - s1N]];
Print["Y^4: s_B - s_N = ", cl[sB4 - s4N], "    s_B - s_N - z1 s_N^R(1) = ", cl[sB4 - s4N - z1 s1N]];
Print["Y^2TrY^2: s_B - s_N(chiral loop = 1/2 Dirac) = ", cl[sB2 - s2N/2]];
(* ---- item-2 numbers ---- *)
Print["---- item 2 ----"];
Print["one-loop Ward violation to O(eps): x = ", cl[(xy[fin1[v1[[1]], 1], fin1[v1[[2]], 1]] - {fin1[s1, 1], fin1[-2 eps s1, 1]})[[1]]]];
Print["finite kinetic CT (5+xi)/6=1 inserted in one-loop diagrams: {x,y} = ", cl /@ (xy[fin1[2 v1q[[1]]], fin1[2 v1q[[2]]]] - {fin1[s1q], fin1[-2 eps s1q]})];
(* ---- pole-convention test: per-loop normalisation factor f(eps) instead of Exp[eps EulerGamma] ---- *)
totals[f_] := Block[{fin2, fin1, r4, r2},
    fin2[x_] := Normal[Series[x f^2 Exp[-2 eps Lp], {eps, 0, 0}]] /. {Zeta[3] -> z3};
    fin1[x_, o_ : 0] := Normal[Series[x f Exp[-eps Lp], {eps, 0, o}]] /. {Zeta[3] -> z3};
    r4 = X2[vR, sR] + X2[vC, sC] + xy[fin1[3 cv v1[[1]] + 2 ck v1q[[1]]], fin1[3 cv v1[[2]] + 2 ck v1q[[2]]]] - {fin1[2 cv s1 + ck s1q], fin1[-2 eps (2 cv s1 + ck s1q)]};
    r2 = X2[vVPi, sVP] + X1[vPtrI, sPtr, 1/eps] + X1[vPevI, sPev, 1/eps] + X1[vPfiI, sPfi, 1];
    {cl[r4[[1]]], cl[r2[[1]]], cl[fin2[sR + sC] + fin1[2 cv s1 + ck s1q]]}];
Print["---- convention test: {x(Y^4), x(Y^2TrY^2), s_B(Y^4)} ----"];
Print["MS-bar (default):                 ", totals[1]];
Print["MS (factor (4 pi)^eps e^(-gamma eps) per loop, c=Log[4Pi]-EulerGamma kept symbolic as cc0): ", totals[Series[Exp[eps cc0], {eps, 0, 6}]]];
Print["Gamma(1+eps) normalisation:       ", totals[Series[Gamma[1 + eps] Exp[eps EulerGamma], {eps, 0, 6}]]];
Print["1/Gamma(1-eps) normalisation:     ", totals[Series[Exp[-eps EulerGamma]/Gamma[1 - eps], {eps, 0, 6}]]];
