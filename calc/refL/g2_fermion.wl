(* Referee, Track L: fermion two-point function, two loops, Feynman gauge, phat = 0.  I(p) = i s(p^2) pbarslash P_R.
   NDR ("N": open line vector-like, chiral loop = 1/2 Dirac loop, MS-bar) and BMHV ("B": barred vertices, one-loop counterterms of 2004.14398).
   Units a^n x colour.  Factors: genuine two-loop self-energy +1 x Int Int (string); closed loop -1;
     crossed: colour C_2 (C_2 - C_A/2);  three-gluon diagram: T T T f = (i/2) C_A C_2 -> -1/2 with V3 legs in matrix order;
     gluon loop in the gluon line: -1/2 (symmetry 1/2);  ghost loop: -1 (closed ghost loop, f f = -C_A, see report).
   Gluon line with self-energy / counterterm insertion K:  g/D -> -Pi/D^2.
   Routing differs from the author's: fermion -k (D1), dressed gluon k+p (D2^2), inner loop l+p (D4), l-k (D5). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "refL_engine.wl"}]];
r = mu[1]; s = mu[2]; al = mu[3]; be = mu[4]; i1 = mu[5]; i2 = mu[6]; i3 = mu[7];
run[sc_] := Module[{h, S, res = <||>, q = kq + pq, tr2, isB = (sc === "B")},
   h = If[isB, d4, dD];
   S[list_] := -trS[Join[{pq}, list], h]/4;          (* s-projection, pp = -1; the 1/2 of P_R included *)
   tr2 = -h[q, q] h[r, s] + h[r, q] h[s, q];
   res["s1"] = -I1[S[{r, -kq, r}], {1, 1}];
   res["s1q"] = -I1[S[{r, -kq, r}] h[kq, kq], {2, 1}];                   (* kinetic counterterm on the fermion line *)
   (* C_2^2 and crossed (routing of the Track H referee) *)
   res["R"] = I2[S[{r, kq + pq, s, lq + pq, s, kq + pq, r}], {1, 2, 0, 1, 1}];
   res["C"] = I2[S[{s, -lq, r, kq - lq, s, kq + pq, r}], {1, 1, 1, 1, 1}];
   (* gluon-line insertions *)
   res["VPf"] = -I2[S[{r, -kq, s}] trS[{r, lq + pq, s, lq - kq}, h]/2, {1, 2, 0, 1, 1}];
   res["VPg"] = -(1/2) I2[S[{r, -kq, s}] con[v3[{r, q}, {al, -lq - pq}, {be, lq - kq}] v3[{s, -q}, {al, lq + pq}, {be, kq - lq}]], {1, 2, 0, 1, 1}];
   res["VPgh"] = -I2[S[{r, -kq, s}] dD[r, lq + pq] dD[s, lq - kq], {1, 2, 0, 1, 1}];
   res["T3"] = -(1/2) I2[con[S[{i1, lq + pq, i2, kq + pq, i3}] v3[{i1, lq}, {i2, kq - lq}, {i3, -kq}]], {1, 1, 1, 1, 1}];
   (* gluon counterterms on the line k+p:  + Int string K /(D1 D2^2) *)
   res["Ks"] = I1[S[{r, -kq, s}] (-(2/3) tr2), {1, 2}];                                                   (* x S_2/eps *)
   res["Ke"] = If[isB, I1[S[{r, -kq, s}] (1/3) (dD[q, q] - d4[q, q]) d4[r, s], {1, 2}], 0];               (* x S_2/eps *)
   res["Kf"] = If[isB, I1[S[{r, -kq, s}] ((5/6) tr2 + (1/3) d4[q, q] d4[r, s]), {1, 2}], 0];              (* x S_2 *)
   res["Kym"] = I1[S[{r, -kq, s}] (5/3) (-dD[q, q] dD[r, s] + dD[r, q] dD[s, q]), {1, 2}];                (* x C_A/eps *)
   res];
cs = -1/eps;
Do[
  Print["=========== scheme ", sc, " ==========="];
  x = run[sc]; cf = If[sc === "B", 1, 0];
  s1R[sc] = fin1[x["s1"]] + cs + cf;
  Print["one loop (C_2): s = ", out1[x["s1"]], "    renormalised ", cl[s1R[sc]]];
  y4[sc] = fin2[x["R"] + x["C"]] + fin1[2 cs x["s1"] + (cs + cf) x["s1q"]];
  y2[sc] = fin2[x["VPf"]] + fin1[(x["Ks"] + x["Ke"])/eps + x["Kf"]];
  pcs = <|"crossed x(-1/2)" -> fin2[-x["C"]/2], "gluon loop in gluon line" -> fin2[x["VPg"]], "ghost loop in gluon line" -> fin2[x["VPgh"]],
    "three-gluon diagram" -> fin2[x["T3"]], "vertex ct (C_A) x 2" -> fin1[2 cs x["s1"]], "YM gluon ct 5/(3 eps)" -> fin1[x["Kym"]/eps]|>;
  KeyValueMap[Print["    ", #1, ": ", cl[#2]] &, pcs];
  ya[sc] = Total[Values[pcs]];
  Print["C_2^2:   s = ", cl[y4[sc]]]; Print["C_2 S_2: s = ", cl[y2[sc]]]; Print["C_2 C_A: s = ", cl[ya[sc]]],
  {sc, {"N", "B"}}];
Print["=========== comparison ==========="];
z1 = Simplify[s1R["B"] - s1R["N"]]; Print["z1 = ", z1];
Print["C_2^2:   s_B - s_N - z1 s_N^R(1) = ", cl[Simplify[y4["B"] - y4["N"] - z1 s1R["N"]]], "     [author 1/(6 eps) + 5/36]"];
Print["C_2 S_2: s_B - s_N = ", cl[Simplify[y2["B"] - y2["N"]]], "     [author 7/(18 eps) - 149/108]"];
Print["C_2 C_A: s_B - s_N = ", cl[Simplify[ya["B"] - ya["N"]]], "     [author -23/(18 eps) + 245/54]"];
Print["author BMHV poles: (-1/(2 eps^2) - 7/(12 eps)) C_2^2 + (-1/eps^2 + 107/(36 eps)) C_A C_2 - 1/(9 eps) C_2 S_2;  NDR C_A C_2 pole -1/eps^2 + 17/(4 eps)"];
(* anomalous dimension of the fermion field in NDR from the L-dependence (Feynman gauge), RG check:  see report *)
Print["NDR: coefficient of Lp in s^(2): C_2^2 ", Coefficient[y4["N"] /. eps -> Infinity, Lp, 1], ",  C_2 S_2 ", Coefficient[y2["N"] /. eps -> Infinity, Lp, 1], ",  C_2 C_A ", Coefficient[ya["N"] /. eps -> Infinity, Lp, 1]];
(* ---- validation that is not a target: RG consistency in NDR and the QCD quark-field anomalous dimension (Feynman gauge) ----
   [-2 d/dL + beta_a d/da + beta_xi d/dxi - 2 gamma](1 + a s1 + a^2 s2) = 0, s1 = xi (1 - L) C_2 (so xi ds1/dxi = s1), gamma_1 = xi C_2:
     gamma_2 = -ds2/dL + (z - b0) s1 - gamma_1 s1 :  C_2 C_A: -ds2/dL - 2 s1 ;  C_2 S_2: -ds2/dL ;  C_2^2: -ds2/dL - s1 . *)
s1N = s1R["N"]; dl[x_] := D[x /. eps -> Infinity, Lp];
Print["RG check (NDR): gamma_2[C_2 C_A] = ", Simplify[-dl[ya["N"]] - 2 s1N], ",  gamma_2[C_2 S_2] = ", Simplify[-dl[y2["N"]]], ",  gamma_2[C_2^2] = ", Simplify[-dl[y4["N"]] - s1N],
  "    [Larin-Vermaseren hep-ph/9302208 Eq.(7), Feynman gauge: -3/2 C_F^2 + 17/2 C_F C_A - C_F n_f (n_f = S_2);  Chetyrkin-Retey hep-ph/9910332 Eq.(C.14): 25/4 + 2 xi + xi^2/4]"];
