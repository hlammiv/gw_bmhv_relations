(* Track J4, step 2 (cross-check only, uses the massless two-loop engine of calc/trackH):
   class-by-class exact Ward violation at p != 0 (h5 ward[], "G" and "Q" projections), to compare with the
   nested mode rule of j1 class by class, and to check that the rainbow h22 class plus the finite-counterterm
   breaking diagram cf*Fmis equals the hard-region value (soft region = -cf Fmis). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "trackH", "h_engine.wl"}]];
pv = {P, 0, 0, 0}; gx = 1 - xi;
comp[K] = kv; comp[L] = lv; comp[Pv] = pv; comp[KP] = kv + pv; comp[LP] = lv + pv; comp[mL] = -lv; comp[KL] = kv - lv; comp[LK] = lv - kv;
r = idx[1]; s = idx[2]; hKL = h11 - 2 h12 + h22;
un5[j_] := UnitVector[5, j]; un2[j_] := UnitVector[2, j];
phx[terms_, ss_, kk_, uv_] := Flatten[Table[{t, {gx t[[1]], t[[2]] /. ss -> kk, t[[3]] + uv}}, {t, terms}], 1];
toC[expr_] := expr /. pr[a_, b_] :> mdot[comp[a], comp[b]];
tr2[pf_, terms_, extra_ : 1] := Sum[t[[1]] wick2[pf[t[[2]]] extra, t[[3]]], {t, terms}];
tr1[pf_, terms_, extra_ : 1] := Sum[t[[1]] wick1[pf[t[[2]]] extra, t[[3]]], {t, terms}];
e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
cs = -xi/eps; cf = (5 + xi)/6;
qb2 = mdot[kv + pv, kv + pv];
photonCT[] := Module[{A, B, kb2x},
   A = (2/(3 eps)) mdot[kv, kv] + h11/(3 eps) + mdot[kv, kv]/3; B = -2/(3 eps); kb2x = mdot[kv, kv];
   {{-A, "g", 0}, {-B, "kk", 0}, {-2 gx (A + B kb2x), "kk", 1}, {-gx^2 (A kb2x + B kb2x^2), "kk", 2}}];
classes[pj_] := Module[{pf, t1, X1, Fdef, Fmis, PX, ct, vpt},
   pf[list_] := If[pj === "G", toC[contract[trG[Join[{idx[9]}, list /. mu -> idx[9]]], 4]], toC[contract[trG[Join[{Pv}, list /. mu -> Pv]], 4]]];
   t1 = phx[{{1, {r, mu, r}, {1, 2}}}, r, K, un2[1]];
   X1 = -tr1[pf, t1, h11];
   Fdef = 2 (-tr1[pf, Map[{#[[1]], #[[2]], #[[3]] + un2[2]} &, t1], h11 qb2]);
   Fmis = tr1[pf, phx[{{1, {r, KP, mu, KP, r}, {1, 2}}}, r, K, un2[1]]];
   ct = photonCT[];
   PX = -Sum[wick1[c[[1]] pf[If[c[[2]] === "g", {r, mu, r}, {K, mu, K}]] h11, {2 + c[[3]], 2}], {c, ct}];
   vpt = {{1, {r, mu, s}, {r, L, s, LK}, 0}, {gx, {K, mu, s}, {K, L, s, LK}, 1}, {gx, {r, mu, K}, {r, L, K, LK}, 1}, {gx^2, {K, mu, K}, {K, L, K, LK}, 2}};
   <|"Rr11+Fdef" -> e2[tr2[pf, phx[phx[{{1, {r, mu, s, LP, s, KP, r}, {1, 3, 0, 1, 1}}, {1, {r, KP, s, LP, s, mu, r}, {1, 3, 0, 1, 1}}}, r, K, un5[1]], s, KL, un5[5]], h11]] + e1[(cs + cf) Fdef],
     "Rr22+cf Fmis" -> e2[tr2[pf, phx[phx[{{1, {r, KP, s, mu, s, KP, r}, {1, 2, 0, 2, 1}}}, r, K, un5[1]], s, KL, un5[5]], h22]] + e1[cf Fmis],
     "Rr22 alone" -> e2[tr2[pf, phx[phx[{{1, {r, KP, s, mu, s, KP, r}, {1, 2, 0, 2, 1}}}, r, K, un5[1]], s, KL, un5[5]], h22]],
     "cf Fmis alone" -> e1[cf Fmis],
     "Cc11+Cc22+2cs X1" -> e2[tr2[pf, phx[phx[{{1, {s, mL, r, KL, s, mu, r}, {1, 2, 1, 1, 1}}}, r, K, un5[1]], s, LP, un5[4]], h11]
        + tr2[pf, phx[phx[{{1, {s, mu, r, KL, s, KP, r}, {1, 1, 2, 1, 1}}}, r, K, un5[1]], s, LP, un5[4]], h22]] + e1[2 cs X1],
     "CcKL" -> e2[tr2[pf, phx[phx[{{1, {s, mL, r, mu, s, KP, r}, {1, 1, 1, 1, 2}}}, r, K, un5[1]], s, LP, un5[4]], hKL]],
     "VP+PX" -> e2[Sum[t[[1]] wick2[toC[contract[If[pj === "G", trG[Join[{idx[9]}, t[[2]] /. mu -> idx[9]]], trG[Join[{Pv}, t[[2]] /. mu -> Pv]]] (-1/2) trG[t[[3]]], 4]] h11, {2 + t[[4]], 2, 1, 0, 1}], {t, vpt}]] + e1[PX]|>];
wG = classes["G"]; wQ = classes["Q"];
xy[G_, Q_] := Module[{x, y}, Simplify[{x, y} /. First[Solve[{G == 16 x + 4 y, Q == 4 P2 x + 4 P2 y}, {x, y}]]]];
Do[Print[k, ":   {x, y} = ", Map[Collect[#, {eps, Lp}, Factor] &, xy[wG[k], wQ[k]]]], {k, Keys[wG]}];
