(* Track J4c, g4: direct massless check of the new non-abelian groups of g3 (C_F C_A, B Ward violation).
   Reads g3_export.m: for each group (Gamma, j) the two-loop Ward-insertion integrand (P1 and P2 projections, the
   same integrand the rule used) and the one-loop counterterm graph built from the LAGRANGIAN counterterm values
   (non-abelian vertex counterterm, gauge-loop counterterm), not from the rule's automatic -K.
   Evaluates them at p != 0 exactly with the massless two-loop IBP/Schwinger engine of calc/trackH (wick2, wick1)
   and compares x (and y = 0, no log) with the rule value of g3.  Shared with g3: the integrand only. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "trackH", "h_engine.wl"}]];
pv = {P, 0, 0, 0};
Get[FileNameJoin[{DirectoryName[$InputFileName], "g3_export.m"}]];
rep = {kk -> mdot[kv, kv], kl -> mdot[kv, lv], kp -> mdot[kv, pv], ll -> mdot[lv, lv], lp -> mdot[lv, pv], pp -> P^2,
   Hkk -> h11, Hkl -> h12, Hll -> h22};
e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
two[ts_] := Sum[wick2[Expand[t[[1]] /. rep], t[[2]]], {t, ts}];
one[ts_] := Sum[wick1[Expand[t[[1]] /. rep], t[[2, 1 ;; 2]]], {t, ts}];
cl[x_] := Collect[x, {eps, Lp}, Factor];
tot = 0; totr = 0;
Do[Module[{g = grp[i], p1, p2, x, y, t0 = AbsoluteTime[]},
   p1 = Simplify[e2[two[g[[2]]]] + e1[one[g[[4]]]]];
   p2 = Simplify[(e2[two[g[[3]]]] + e1[one[g[[5]]]])/P2];
   x = cl[Simplify[(4 p1 - p2)/3]]; y = cl[Simplify[4 (p2 - p1)/3]];
   tot += x; totr += g[[6]];
   Print[g[[1]], ":  direct x = ", x, "   y = ", y];
   Print["      rule x = ", cl[g[[6]]], "    direct - rule = ", Simplify[x - g[[6]]], "   (", Round[AbsoluteTime[] - t0], " s)"]],
  {i, 0, ngrp - 1}];
Print["sum of new groups: direct ", cl[Simplify[tot]], " ; rule ", cl[totr], " ; difference ", Simplify[tot - totr]];
