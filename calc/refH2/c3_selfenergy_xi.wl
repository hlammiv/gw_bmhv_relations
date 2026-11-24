(* Referee: two-loop fermion two-point function at general xi (symbolic), BMHV and NDR, with the round-1 referee engine.
   Checks the author's s_B, s_N (h5), the log-freeness of the conversion remainders, and the RG input for gamma_psi. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "refH", "ref_engine.wl"}]];
gx = 1 - xi; cs = -xi/eps; cf = (5 + xi)/6;
qv = kf + pf; Q = sl[qv]; LQ = sl[lf + pf]; KL = sl[kf - lf]; mL = sl[-lf]; Lm = sl[lf]; LmK = sl[lf - kf]; PS = sl[pf]; Km = sl[kf];
kb2 = kf . (eta kf); qb2 = qv . (eta qv);
tr[ms__] := Tr[Dot[ms]];
c2[f_] := Sum[eta[[r]] eta[[s]] f[gm[[r]], gm[[r]], gm[[s]], gm[[s]]], {r, 4}, {s, 4}];
c1a[f_] := Sum[eta[[r]] f[gm[[r]], gm[[r]]], {r, 4}];
sOf[x_] := -toInvariants[x]/2;
(* ---- BMHV one loop ---- *)
se1g = c1a[tr[PS, #1, Q, #2, PR] &]; se1x = tr[PS, Km, Q, Km, PR];
s1 = -int1[sOf[se1g], {1, 1}] + gx (-int1[sOf[se1x], {2, 1}]);
s1q = -int1[sOf[se1g qb2], {1, 2}] + gx (-int1[sOf[se1x qb2], {2, 2}]);
(* ---- BMHV Y^4: rainbow (photons: outer k [D1], inner k-l [D5]) and crossed (photons k [D1], l+p [D4]) ---- *)
fR[a_, b_, c_, e_] := tr[PS, a, Q, c, LQ, e, Q, b, PR];      (* a,b outer vertices; c,e inner *)
fC[a_, b_, c_, e_] := tr[PS, c, mL, a, KL, e, Q, b, PR];     (* a,b: photon k ; c,e: photon l+p *)
sR = (int2[sOf[c2[fR]], {1, 2, 0, 1, 1}] + gx int2[sOf[Sum[eta[[s]] fR[Km, Km, gm[[s]], gm[[s]]], {s, 4}]], {2, 2, 0, 1, 1}]
    + gx int2[sOf[Sum[eta[[r]] fR[gm[[r]], gm[[r]], KL, KL], {r, 4}]], {1, 2, 0, 1, 2}] + gx^2 int2[sOf[fR[Km, Km, KL, KL]], {2, 2, 0, 1, 2}]);
sC = (int2[sOf[c2[fC]], {1, 1, 1, 1, 1}] + gx int2[sOf[Sum[eta[[s]] fC[Km, Km, gm[[s]], gm[[s]]], {s, 4}]], {2, 1, 1, 1, 1}]
    + gx int2[sOf[Sum[eta[[r]] fC[gm[[r]], gm[[r]], LQ, LQ], {r, 4}]], {1, 1, 1, 2, 1}] + gx^2 int2[sOf[fC[Km, Km, LQ, LQ]], {2, 1, 1, 2, 1}]);
sB4 = fin2[sR + sC] + fin1[2 cs s1 + (cs + cf) s1q];
(* ---- BMHV Y^2 Tr Y^2: vacuum-polarisation insertion with gauge terms on both photon propagators, and photon counterterms ---- *)
fVP[a_, ap_, b_, bp_] := tr[PS, a, Q, b, PR] (-1) tr[ap, LmK, bp, Lm, PR];
vpF = Sum[eta[[r]] eta[[s]] fVP[gm[[r]], gm[[r]], gm[[s]], gm[[s]]], {r, 4}, {s, 4}];
vpX = Sum[eta[[s]] (fVP[Km, Km, gm[[s]], gm[[s]]] + fVP[gm[[s]], gm[[s]], Km, Km]), {s, 4}];
vpXX = fVP[Km, Km, Km, Km];
sVP = int2[sOf[vpF], {2, 1, 1, 0, 1}] + gx int2[sOf[vpX], {3, 1, 1, 0, 1}] + gx^2 int2[sOf[vpXX], {4, 1, 1, 0, 1}];
(* photon CT: line g/D1 -> -D.K.D ;  K_sing = -(2/(3 eps))(kb kb - kb^2 g) (annihilated by the gauge terms), K_evan = khat^2 g/(3 eps), K_fin = kb^2 g/3 *)
sPtr = -int1[sOf[(2/3) (se1x - kb2 se1g)], {2, 1}];
gT[kap_] := -int1[sOf[-kap se1g], {2, 1}] + 2 gx (-int1[sOf[-kap se1x], {3, 1}]) + gx^2 (-int1[sOf[-kap kb2 se1x], {4, 1}]);
sPev = gT[khat2/3]; sPfi = gT[kb2/3];
sB2 = fin2[sVP] + fin1[(sPtr + sPev)/eps + sPfi];
(* ---- NDR (d-dimensional traces; chiral loop = 1/2 Dirac loop) ---- *)
r = ix[1]; s = ix[2];
sN[l_] := toG[ctr[trD[Join[{Pq}, l]]]]/(4 pp);
n1 = -int1[sN[{r, KPq, r}], {1, 1}] + gx (-int1[sN[{Kq, KPq, Kq}], {2, 1}]);
nR = (int2[sN[{r, KPq, s, LPq, s, KPq, r}], {1, 2, 0, 1, 1}] + gx int2[sN[{Kq, KPq, s, LPq, s, KPq, Kq}], {2, 2, 0, 1, 1}]
    + gx int2[sN[{r, KPq, KLq, LPq, KLq, KPq, r}], {1, 2, 0, 1, 2}] + gx^2 int2[sN[{Kq, KPq, KLq, LPq, KLq, KPq, Kq}], {2, 2, 0, 1, 2}]);
nC = (int2[sN[{s, mLq, r, KLq, s, KPq, r}], {1, 1, 1, 1, 1}] + gx int2[sN[{s, mLq, Kq, KLq, s, KPq, Kq}], {2, 1, 1, 1, 1}]
    + gx int2[sN[{LPq, mLq, r, KLq, LPq, KPq, r}], {1, 1, 1, 2, 1}] + gx^2 int2[sN[{LPq, mLq, Kq, KLq, LPq, KPq, Kq}], {2, 1, 1, 2, 1}]);
nVP = int2[toG[ctr[trD[{Pq, r, KPq, s}] (-1) trD[{r, Lq, s, LKq}]]]/(4 pp), {2, 1, 1, 0, 1}]/2;
nP = -int1[(2/3) (sN[{Kq, KPq, Kq}] - kk sN[{r, KPq, r}]), {2, 1}];
sN4 = fin2[nR + nC] + fin1[cs n1]; sN2 = fin2[nVP] + fin1[nP/eps];
(* ---- output ---- *)
cx[x_] := Collect[x, {eps, Lp}, Factor];
s1B = cx[fin1[s1] + cs + cf]; s1N = cx[fin1[n1] + cs]; z1 = Factor[s1B - s1N];
Print["one loop: s_B^R = ", s1B, "   s_N^R = ", s1N, "   z1 = ", z1];
Print["Y^4:  s_B = ", cx[sB4]]; Print["      s_N = ", cx[sN4]];
aB4 = -xi^2/(2 eps^2) + (xi - 2) (5 xi + 9)/(24 eps) + (3279 xi^2 + 6572 xi - 5491)/2880 + (9 - 7 xi - 11 xi^2)/6 Lp + xi^2/2 Lp^2;
aN4 = -xi^2/(2 eps^2) - 3/(4 eps) - 5/8 + (3 - 2 xi^2)/2 Lp + xi^2/2 Lp^2;
Print["      difference from the author's s_B, s_N (h5): ", Simplify[sB4 - aB4], ", ", Simplify[sN4 - aN4]];
Print["      remainder s_B - s_N - z1 s_N^R(1) = ", d4 = cx[Simplify[sB4 - sN4 - z1 s1N]], "     (author: xi(5xi-1)/(24 eps) + (879xi^2+3212xi-3691)/2880)"];
Print["Y^2TrY^2:  s_B = ", cx[sB2]]; Print["           s_N = ", cx[sN2]];
aB2 = (93 xi^2 - 16 xi - 157)/(720 eps) - (2679 xi^2 + 1792 xi + 94729)/43200 + Lp; aN2 = -1/(2 eps) - 7/4 + Lp;
Print["      difference from the author's s_B, s_N: ", Simplify[sB2 - aB2], ", ", Simplify[sN2 - aN2]];
Print["      remainder s_B - s_N = ", d2 = cx[Simplify[sB2 - sN2]]];
(* conversion constants with the finite two-loop counterterms of 2312.11291 Eq:Sfct_2-Loop *)
f4 = -(3 xi^2 + 519 xi + 4558)/1440; f2 = (471 xi^2 - 92 xi + 1221)/43200;
c0[x_] := Coefficient[Expand[x], eps, 0];
Print["z2(Y^4) = ", Factor[c0[d4] + f4], "    z2(Y^2TrY^2) = ", Factor[c0[d2] + f2], "    [author: (873xi^2+2174xi-12807)/2880, -(552xi^2+471xi+4477)/10800]"];
Print["   values at xi = 0, 3:  ", {c0[d4] + f4, c0[d2] + f2} /. xi -> 0, "  ", {c0[d4] + f4, c0[d2] + f2} /. xi -> 3];
(* anomalous dimension from the RG equation  [mu d/dmu + beta_e e d/de + beta_xi d/dxi - 2 gamma] (1+s) = 0,  mu d/dmu = -2 d/dL,
   beta_e = (2/3) a TrY^2, beta_xi = -(4/3) a TrY^2 xi, gamma = a xi Y^2 + a^2 (g4 Y^4 + g2 Y^2 TrY^2) *)
g2[s1_, s2_] := Simplify[-D[c0[s2], Lp] + (2/3) (s1 - xi D[s1, xi])];
g4[s1_, s2_] := Simplify[-D[c0[s2], Lp] - xi s1];
Print["gamma^(2)[Y^2TrY^2]: BMHV ", g2[s1B, sB2], "   NDR ", g2[s1N, sN2], "     gamma^(2)[Y^4]: BMHV ", g4[s1B, sB4], "   NDR ", g4[s1N, sN4], "   (must be free of Lp and, as claimed, of xi)"];
Print["scheme-change formula (2/3)(z1 - xi z1') = ", Simplify[(2/3) (z1 - xi D[z1, xi])], ";  split: finite counterterm (2/3)(cf - xi cf') = ", Simplify[(2/3) (cf - xi D[cf, xi])],
  " [2208.09006 Table, row -W_3: 5/9], regularised one-loop constant: ", Simplify[(2/3) ((z1 - cf) - xi D[z1 - cf, xi])]];
