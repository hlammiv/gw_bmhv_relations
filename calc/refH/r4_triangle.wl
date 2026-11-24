(* Referee: gamma5-odd entry point.  Two-loop fermion-photon vertex at zero photon momentum with the external photon on a
   closed fermion loop (triangle joined to the open line by two photons of momentum k), charge factor Y_i^2 Tr(Y^3).
   V^mu/e = i a^2 Y_i^2 Tr Y^3 [x gammabar^mu + y pbar^mu pbarslash/pbar^2] P_R.
   Feynman-rule factor (derived in the report): (ie)^5 (-i)^4 (i)^2 (-1) (i/16pi^2)^2 = -i e^5/(256 pi^4) times the integral of
   [open string][loop trace]/(D's), both loop orientations.  Same matrices/rules as r3 (whose gamma5-even results match the
   paper's signs for the Y^5 and Y^3 Tr Y^2 terms of the same equation). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "ref_engine.wl"}]];
Q = sl[kf + pf]; Lm = sl[lf]; LmK = sl[lf - kf]; PS = sl[pf];
tr[ms__] := Tr[Dot[ms]];
c2[f_] := Sum[eta[[r]] eta[[s]] f[r, s], {r, 4}, {s, 4}];
xy[G_, Qp_] := Module[{x, y}, {x, y} /. First[Solve[{G == 8 x + 2 y, Qp == -2 (x + y)}, {x, y}]]];
(* IMPORTANT: the chiral vertex is gammabar^mu P_R, so in a string the projector stands directly AFTER a vertex matrix
   (gamma P_R) S (gamma P_R) S ... .  A projector written after a propagator, tr[... gamma S P_R], equals tr[... gamma P_L S]:
   that is the opposite chirality.  For gamma5-even quantities this is irrelevant; for the triangle it flips the sign.
   run[pl, place]: pl = projector used at the loop vertices; place = "vertex" (correct Feynman rule) or
   "afterprop" (single projector at the end of the trace after the last propagator, as in the author's h4 script). *)
run[pl_, place_] := Module[{fA, fB, G, Qp, lpA, lpB},
   If[place === "vertex",
    lpA[r_, s_, v_] := tr[gm[[r]], pl, LmK, v, pl, LmK, gm[[s]], pl, Lm];
    lpB[r_, s_, v_] := tr[gm[[r]], pl, LmK, gm[[s]], pl, Lm, v, pl, Lm],
    lpA[r_, s_, v_] := tr[gm[[r]], LmK, v, LmK, gm[[s]], Lm, pl];
    lpB[r_, s_, v_] := tr[gm[[r]], LmK, gm[[s]], Lm, v, Lm, pl]];
   (* orientation A: photon on the line l-k (D5 doubled); B: on the line l (D3 doubled); open line right-handed *)
   fA[pr_, v_] := c2[tr[pr, gm[[#1]], PR, Q, gm[[#2]], PR] (-1) lpA[#1, #2, v] &];
   fB[pr_, v_] := c2[tr[pr, gm[[#1]], PR, Q, gm[[#2]], PR] (-1) lpB[#1, #2, v] &];
   G = int2[toInvariants[Sum[eta[[m]] fA[gm[[m]], gm[[m]]], {m, 4}]], {2, 1, 1, 0, 2}] + int2[toInvariants[Sum[eta[[m]] fB[gm[[m]], gm[[m]]], {m, 4}]], {2, 1, 2, 0, 1}];
   Qp = int2[toInvariants[fA[PS, PS]], {2, 1, 1, 0, 2}] + int2[toInvariants[fB[PS, PS]], {2, 1, 2, 0, 1}];
   cl /@ xy[fin2[G], fin2[Qp]]];
Print["gamma5 = i g0 g1 g2 g3: g5^2=1, tr[g5 g0 g1 g2 g3] = ", {g5 . g5 == id4, Tr[g5 . gm[[1]] . gm[[2]] . gm[[3]] . gm[[4]]]}];
Print["projector identity  tr[g S g S P_R] - tr[g P_L S g P_L S] (random 4-vectors; must be 0): ",
  Simplify[tr[gm[[2]], sl[{1, 2, 3, 4}], gm[[3]], sl[{5, 1, -2, 3}], gm[[1]], sl[{2, -1, 4, 1}], PR] - tr[gm[[2]], PL, sl[{1, 2, 3, 4}], gm[[3]], PL, sl[{5, 1, -2, 3}], gm[[1]], PL, sl[{2, -1, 4, 1}]]]];
rR = run[PR, "vertex"]; rL = run[PL, "vertex"];
Print["CORRECT RULE, right-handed loop (P_R after each vertex), right-handed line: {x,y} = ", rR];
Print["   left-handed loop, right-handed line:                                    {x,y} = ", rL];
Print["   gamma5-even part (R+L)/2 = ", Simplify[(rR + rL)/2], "  (Furry: 0);   gamma5-odd part (R-L)/2 = ", cl /@ Simplify[(rR - rL)/2]];
Print["AUTHOR'S PLACEMENT (single P_R at the end of the loop trace, after a propagator): {x,y} = ", run[PR, "afterprop"]];
Print["paper (ChiralQEDv2.tex, i Gamma_{psi psibar A}|div): coefficient of Y^2 Tr Y^3 gammabar^mu P_R is -1/eps;  Track H: +1/eps."];
