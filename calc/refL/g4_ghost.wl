(* Referee, Track L: a test the author did not make.  Ghost two-point function, colour C_A S_2, two loops, Feynman gauge.
   i Gamma_{cbar c} = i p^2 (1 + gt),  one loop gt1 = C_A Int p.(k+p)/(D1 D2)  (p^2 = -1), pole -(3-xi)/(4 eps).
   Two loops: gluon line with fermion-loop insertion and the S_2 gluon two-point counterterms (g/D1 -> -Pi/D1^2).
   If BMHV(ren) = NDR at g(1+z_g), xi(1+z_xi) with z_xi = -2 z_g = z_G = 5/6 S_2 and NO ghost-field conversion, then
     gt2_B - gt2_N = z_G ( -gt1^R + xi d/dxi gt1^R ) + constant  =  -z_G gt1^R(xi=0) + constant,
   i.e. the difference must contain the logarithm of the Landau-gauge one-loop ghost self-energy.  Here g and xi shifts do NOT cancel. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "refL_engine.wl"}]];
r = mu[1]; s = mu[2]; q = kq + pq;
g1 = I1[dD[pq, q], {1, 1}]; gx = -I1[dD[pq, kq] dD[q, kq], {2, 1}];
Print["one loop: gt1 = ", out1[g1], "    d/dxi gt1 = ", out1[gx], "    [Ztilde_3 = 1 + a C_A (3-xi)/(4 eps)]"];
run[sc_] := Module[{h = If[sc === "B", d4, dD], tr2, res = <||>, isB = (sc === "B")},
   tr2 = -h[kq, kq] h[r, s] + h[r, kq] h[s, kq];
   res["ins"] = I2[h[r, pq] h[s, q] trS[{r, lq, s, lq - kq}, h]/2, {2, 1, 1, 0, 1}];
   res["Ks"] = -I1[h[r, pq] h[s, q] (-(2/3) tr2), {2, 1}];
   res["Ke"] = If[isB, -I1[d4[r, pq] d4[s, q] (1/3) (dD[kq, kq] - d4[kq, kq]) d4[r, s], {2, 1}], 0];
   res["Kf"] = If[isB, -I1[d4[r, pq] d4[s, q] ((5/6) tr2 + (1/3) d4[kq, kq] d4[r, s]), {2, 1}], 0];
   res];
Do[x = run[sc];
  pc = <|"fermion-loop insertion" -> fin2[x["ins"]], "ct sing" -> fin1[x["Ks"]/eps], "ct evan" -> fin1[x["Ke"]/eps], "ct fin" -> fin1[x["Kf"]]|>;
  Print["=========== scheme ", sc, " ==========="]; KeyValueMap[Print["   ", #1, ": ", cl[#2]] &, pc];
  G2[sc] = Total[Values[pc]]; Print["gt2 [C_A S_2] = ", cl[G2[sc]]], {sc, {"N", "B"}}];
Print["=========== comparison ==========="];
Print["2504.06080 ghost counterterm (S_2 part, C_A = 2): g^4 S_2 (1/(2 eps^2) - 23/(18 eps)) cbar boxbar c  =>  pole of gt2_B per C_A S_2 = -1/(4 eps^2) + 23/(36 eps)"];
dG = cl[Simplify[G2["B"] - G2["N"]]]; Print["gt2_B - gt2_N = ", dG];
g1R = fin1[g1] + 1/(2 eps); gxR = fin1[gx] - 1/(4 eps);
pred = Expand[(5/6) (-g1R + gxR)];
Print["prediction of the conversion, (5/6)(-gt1^R + d/dxi gt1^R) = ", cl[pred], ";   difference minus prediction = ", cl[Simplify[dG - pred]], "   (must be free of Lp)"];
Print["without the gauge-parameter shift (coupling shift only), 2 z_g gt1^R = ", cl[Expand[-(5/6) g1R]], ";   difference minus that = ", cl[Simplify[dG + (5/6) g1R]]];
