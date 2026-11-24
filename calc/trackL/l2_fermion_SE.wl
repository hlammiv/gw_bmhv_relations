(* Track L, script 2: fermion two-point function at two loops, Feynman gauge, phat = 0, non-abelian.
   I(p) = i s(p^2) pbarslash P_R.  Colour structures C_2^2, C_2 S_2, C_2 C_A.
   Scheme "B": BMHV with the one-loop counterterms of 2004.14398 (Eqs. SingularCT1Loop_NoScalarContrib, FiniteCT1Loop);
   scheme "N": anticommuting gamma5 = vector-like open line, chiral loop = 1/2 Dirac loop, MS-bar counterterms.
   Units: one loop a = g^2/(16 pi^2), two loops a^2. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "l_engine.wl"}]];
r = idx[1]; s = idx[2]; al = idx[3]; be = idx[4]; al2 = idx[5]; ia = idx[6]; ib = idx[7]; ic = idx[8];
e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_, o_ : 0] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, o}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
cl[x_] := Collect[x, {eps, Lp}, Simplify];
KP = K + Pv; LP = L + Pv;
run[scheme_] := Module[{ty, S, pf, Ktr, res = <||>, tr4d, isB = (scheme === "B")},
   ty = If[isB, pr4, prD];
   S[list_] := trM[Join[{Pv}, list], ty];
   pf[x_] := toCompM[contractM[x]]/(4 P^2);
   tr4d[i_, j_] := -ty[K, K] ty[i, j] + ty[i, K] ty[j, K];           (* transverse structure in the scheme's metric *)
   res["I1"] = -wick1[pf[S[{r, KP, r}]], {1, 1}];
   res["IF"] = -wick1[pf[S[{r, KP, r}] ty[KP, KP]], {1, 2}];
   (* gluon counterterm insertions: g^{rho sigma} -> -K^{rho sigma}, gluon index 1 -> 2 *)
   res["Ps"] = -wick1[pf[S[{al, KP, al2}] (-(-(2/3) tr4d[al, al2]))], {2, 1}];                                   (* x S_2/eps *)
   res["Pe"] = If[isB, -wick1[pf[S[{al, KP, al2}] (-((1/3) h11 pr4[al, al2]))], {2, 1}], 0];                     (* x S_2/eps *)
   res["Pf"] = If[isB, -wick1[pf[S[{al, KP, al2}] (-((5/6) tr4d[al, al2] + (1/3) pr4[K, K] pr4[al, al2]))], {2, 1}], 0];   (* x S_2 *)
   res["Pym"] = -wick1[pf[S[{al, KP, al2}] (-((5/3) (-prD[K, K] prD[al, al2] + prD[al, K] prD[al2, K])))], {2, 1}];     (* x C_A/eps *)
   res["R"] = wick2[pf[S[{r, KP, s, LP, s, KP, r}]], {1, 2, 0, 1, 1}];
   res["C"] = wick2[pf[S[{s, -L, r, K - L, s, KP, r}]], {1, 1, 1, 1, 1}];
   res["VPf"] = wick2[pf[S[{r, KP, s}] (-1/2) trM[{r, L, s, L - K}, ty]], {2, 1, 1, 0, 1}];
   res["VPg"] = -(1/2) wick2[pf[S[{r, KP, s}] v3D[{r, K}, {al, -L}, {be, L - K}] v3D[{s, -K}, {al, L}, {be, K - L}]], {2, 1, 1, 0, 1}];
   res["VPgh"] = -wick2[pf[S[{r, KP, s}] prD[r, L] prD[s, L - K]], {2, 1, 1, 0, 1}];
   res["T3"] = (1/2) wick2[pf[S[{ic, -L, ib, -K, ia}] v3D[{ia, K + Pv}, {ib, L - K}, {ic, -L - Pv}]], {1, 1, 1, 1, 1}];
   res];
cs = -1/eps;
Do[
  Print["================ scheme ", sc, " ================"];
  r0 = run[sc]; cf = If[sc === "B", 1, 0];
  s1[sc] = e1[r0["I1"]] + cs + cf;
  Print["one loop (units C_2): s = ", cl[e1[r0["I1"]]], "   renormalised: ", cl[s1[sc]]];
  y4[sc] = e2[r0["R"] + r0["C"]] + e1[(cs + cf) r0["IF"] + 2 cs r0["I1"]];
  y2[sc] = e2[r0["VPf"]] + e1[(r0["Ps"] + r0["Pe"])/eps + r0["Pf"]];
  pcs = <|"crossed x(-1/2)" -> e2[-(1/2) r0["C"]], "gluon loop in gluon line" -> e2[r0["VPg"]], "ghost loop in gluon line" -> e2[r0["VPgh"]],
    "three-gluon vertex diagram" -> e2[r0["T3"]], "vertex CT (C_A part) x2" -> e1[2 cs r0["I1"]], "gluon CT (YM, 5/(3 eps) S_GG)" -> e1[r0["Pym"]/eps]|>;
  KeyValueMap[Print["   ", #1, ": ", cl[#2]] &, pcs];
  ya[sc] = Total[Values[pcs]];
  Print["C_2^2:    s = ", cl[y4[sc]]];
  Print["C_2 S_2:  s = ", cl[y2[sc]]];
  Print["C_2 C_A:  s = ", cl[ya[sc]]],
  {sc, {"N", "B"}}];
Print["================ comparison ================"];
Print["2504.06080 two-loop divergent fermion self-energy (C_A = 2): s_div = (-1/(2 eps^2) - 7/(12 eps)) C_2^2 + (-1/eps^2 + 107/(36 eps)) C_A C_2 - 1/(9 eps) C_2 S_2"];
z1 = Simplify[s1["B"] - s1["N"]];
Print["z1 = ", z1, " C_2"];
Print["C_2^2:   s_B - s_N - z1 s_N^R(1) = ", cl[Simplify[y4["B"] - y4["N"] - z1 s1["N"]]]];
Print["C_2 S_2: s_B - s_N = ", cl[Simplify[y2["B"] - y2["N"]]]];
Print["C_2 C_A: s_B - s_N = ", cl[Simplify[ya["B"] - ya["N"]]]];
(* anomalous dimension check in NDR (Feynman gauge): gamma_2 from -dL s2 - xi s1 etc. is gauge dependent; print L coefficients *)
Print["NDR: L-coefficients of s^(2): C_2^2 ", Coefficient[y4["N"] /. eps -> Infinity, Lp, 1] /. Lp -> 0, ",  C_2 S_2 ", Coefficient[y2["N"] /. eps -> Infinity, Lp, 1], ",  C_2 C_A ", Coefficient[ya["N"] /. eps -> Infinity, Lp, 1] /. Lp -> 0];
