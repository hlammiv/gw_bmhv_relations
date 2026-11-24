(* Two-loop violation of the fermion Ward identity in BMHV chiral QED (Feynman gauge), phat = 0.
   X^mu = V^mu(p,p)/(e Y) - dI/dpbar_mu = i [ x gammabar^mu + y pbar^mu pbarslash/pbar^2 ] P_R ,
   I = amputated 1PI two-point insertion (tree: i pslash), V = amputated vertex at zero photon momentum.
   A counterterm  c psibar i dbarslash P_R psi  (no vertex partner) shifts x by -c, so x = required coefficient.
   Exact identity used: X = sum over open fermion lines j of the diagram with
        i qbarslash_j/q_j^2  ->  - i qhat_j^2 gammabar^mu/(q_j^2)^2            ("defect"),
   plus the mismatch of the finite one-loop counterterm (kinetic term without vertex).
   Units: x^(1) in e^2 Y^2/(16 pi^2);  x^(2) in e^4/(256 pi^4), colour structures Y^4 and Y^2 Tr(Y^2). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "h_engine.wl"}]];
pv = {P, 0, 0, 0};
comp[K] = kv; comp[L] = lv; comp[Pv] = pv; comp[KP] = kv + pv; comp[LP] = lv + pv; comp[mL] = -lv; comp[KL] = kv - lv; comp[LK] = lv - kv;
toComp[expr_] := expr /. pr[a_, b_] :> mdot[comp[a], comp[b]];
(* projections of an open string (list with free index mu) *)
pG[list_] := toComp[contract[trG[Join[{idx[9]}, list /. mu -> idx[9]]], 4]];
pQ[list_] := toComp[contract[trG[Join[{Pv}, list /. mu -> Pv]], 4]];
r = idx[1]; s = idx[2];
kb2 = mdot[kv, kv]; qb2 = mdot[kv + pv, kv + pv];
hKL = h11 - 2 h12 + h22;

res = Association[];
Do[
  pp = If[pj === "G", pG, pQ];
  (* ---- one loop ---- *)
  X1 = -wick1[pp[{r, mu, r}] h11, {1, 2}];
  Fdef = 2 (-wick1[pp[{r, mu, r}] h11 qb2, {1, 3}]);          (* times c = c_s + c_f *)
  Fmis = wick1[pp[{r, KP, mu, KP, r}], {1, 2}];                 (* times c_f *)
  (* photon counterterm insertions, defect on the fermion line; Y^2 Tr Y^2 *)
  Ptr = -wick1[-(-(2/3) (pp[{K, mu, K}] - kb2 pp[{r, mu, r}])) h11, {2, 2}];   (* times 1/eps: transverse 4-dim sct *)
  Pev = -wick1[-((1/3) h11 pp[{r, mu, r}]) h11, {2, 2}];                        (* times 1/eps: evanescent sct *)
  Pfi = -wick1[-((1/3) kb2 pp[{r, mu, r}]) h11, {2, 2}];                        (* finite ct *)
  (* ---- two loops ---- *)
  RA = wick2[pp[{r, mu, s, LP, s, KP, r}] h11, {1, 3, 0, 1, 1}];
  RC = wick2[pp[{r, KP, s, LP, s, mu, r}] h11, {1, 3, 0, 1, 1}];
  RB = wick2[pp[{r, KP, s, mu, s, KP, r}] h22, {1, 2, 0, 2, 1}];
  C1 = wick2[pp[{s, mL, r, KL, s, mu, r}] h11, {1, 2, 1, 1, 1}];
  C2 = wick2[pp[{s, mL, r, mu, s, KP, r}] hKL, {1, 1, 1, 1, 2}];
  C3 = wick2[pp[{s, mu, r, KL, s, KP, r}] h22, {1, 1, 2, 1, 1}];
  vpnum = If[pj === "G", trG[{idx[9], r, idx[9], s}], trG[{Pv, r, Pv, s}]] (-1/2) trG[{r, L, s, LK}];
  VP = wick2[toComp[contract[vpnum, 4]] h11, {2, 2, 1, 0, 1}];
  res[pj] = <|"X1" -> X1, "Fdef" -> Fdef, "Fmis" -> Fmis, "Ptr" -> Ptr, "Pev" -> Pev, "Pfi" -> Pfi,
    "R" -> RA + RB + RC, "C" -> C1 + C2 + C3, "VP" -> VP|>,
  {pj, {"G", "Q"}}];

e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_, o_ : 0] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, o}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
xy[G_, Q_] := Module[{x, y}, {x, y} /. First[Solve[{G == 16 x + 4 y, Q == 4 P2 x + 4 P2 y}, {x, y}]]];
show[name_, G_, Q_] := Module[{v = xy[G, Q]}, Print[name, ":  x = ", Collect[v[[1]], {eps, Lp}, Simplify], "    y = ", Collect[v[[2]], {eps, Lp}, Simplify]]; v];

Print["one loop (expected x = (5+xi)/6 = 1, y = 0):"];
show["X1", e1[res["G"]["X1"]], e1[res["Q"]["X1"]]];
Print["one-loop defect integral to O(eps) (needed at two loops; not a rational number):"];
show["X1 to O(eps)", e1[res["G"]["X1"], 1], e1[res["Q"]["X1"], 1]];
cs = -1/eps; cf = 1;
Print["---- Y^4 ----"];
vR = show["rainbow", e2[res["G"]["R"]], e2[res["Q"]["R"]]];
vC = show["crossed", e2[res["G"]["C"]], e2[res["Q"]["C"]]];
vF = show["fermion CT (sing+fin) on line", e1[(cs + cf) res["G"]["Fdef"] + cf res["G"]["Fmis"]], e1[(cs + cf) res["Q"]["Fdef"] + cf res["Q"]["Fmis"]]];
vFf = show["   of which finite CT", e1[cf res["G"]["Fdef"] + cf res["G"]["Fmis"]], e1[cf res["Q"]["Fdef"] + cf res["Q"]["Fmis"]]];
vV = show["vertex CT (sing) x2", e1[2 cs res["G"]["X1"]], e1[2 cs res["Q"]["X1"]]];
tot4 = vR + vC + vF + vV;
Print["TOTAL Y^4:  x = ", Collect[tot4[[1]], {eps, Lp}, Simplify], "   y = ", Simplify[tot4[[2]]]];
Print["   paper (DivWard3, FiniteWard3, Sfct2L):  x = -5/(6 eps) - 127/36"];
Print["---- Y^2 Tr(Y^2) ----"];
vVP = show["vac.pol. insertion", e2[res["G"]["VP"]], e2[res["Q"]["VP"]]];
vP = show["photon CT (sing 4d + sing evan + fin)", e1[(res["G"]["Ptr"] + res["G"]["Pev"])/eps + res["G"]["Pfi"]], e1[(res["Q"]["Ptr"] + res["Q"]["Pev"])/eps + res["Q"]["Pfi"]]];
show["   of which sing 4d", e1[res["G"]["Ptr"]/eps], e1[res["Q"]["Ptr"]/eps]];
show["   of which sing evan", e1[res["G"]["Pev"]/eps], e1[res["Q"]["Pev"]/eps]];
show["   of which finite", e1[res["G"]["Pfi"]], e1[res["Q"]["Pfi"]]];
tot2 = vVP + vP;
Print["TOTAL Y^2 TrY^2:  x = ", Collect[tot2[[1]], {eps, Lp}, Simplify], "   y = ", Simplify[tot2[[2]]]];
Print["   paper:  x = +2/(9 eps) + 1/27"];
