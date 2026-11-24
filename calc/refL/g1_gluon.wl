(* Referee, Track L: gauge-boson two-point function, Feynman gauge, phat = 0.
   One loop (fermion loop S_2; Yang-Mills C_A) and two loops, colour C_A S_2, in NDR ("N") and BMHV ("B").
   Units: i a^n x colour, a = g^2/16 pi^2;  Pi^{mu nu} = T (p^mu p^nu - p^2 g^{mu nu}) + N p^mu p^nu.
   Factors (derived in referee_report.md, Sec. A):
     (i)   vertex-type fermion loop:        colour (C_2 - C_A/2) S_2            ->  -1/2 * Int Int tr[...]
     (ii)  triangle + three-gluon vertex:   symmetry 1/2 x two orientations x two positions, i f f S_2 -> -1 * Int Int V3 tr
     (iii) gluon loop, fermion insertion:   1/2 x 2 lines                       ->  -1 * Int Int V3 V3 tr
     (v)   C_A part of the fermion-gluon vertex counterterm, 2 vertices: 2 (-1/eps) * one loop
     (vi)  gluon loop with two-point counterterm K:   + Int V3 V3 K /(D^2 D)
     (vii) gluon loop with three-gluon counterterm c3: - c3 Int V3(ct) V3
   Momentum routings differ from the author's (triangle on the k-lines, insertion on the k+p line, ct vertex at nu). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "refL_engine.wl"}]];
m = mu[1]; n = mu[2]; al = mu[3]; be = mu[4]; ga = mu[5]; de = mu[6]; be2 = mu[7]; rh = mu[8];
run[sc_] := Module[{h, Dg, r = <||>, ext, VA, VB, K1, Ks, Ke, Kf, tr2, pj},
   h = If[sc === "B", d4, dD]; Dg = If[sc === "B", 4, d];
   VA = v3[{m, pq}, {al, kq}, {be, -kq - pq}];
   Do[
    ext = If[pj === "G", h[m, n], h[m, pq] h[n, pq]];
    (* one loop *)
    r[{pj, "f1"}] = -I1[ext trS[{m, kq, n, kq + pq}, h]/2, {1, 1}];
    r[{pj, "gl"}] = -(1/2) I1[ext VA v3[{n, -pq}, {al, -kq}, {be, kq + pq}], {1, 1}];
    r[{pj, "gh"}] = -I1[ext dD[m, kq + pq] dD[n, kq], {1, 1}];
    r[{pj, "xi"}] = I1[ext VA v3[{n, -pq}, {be2, -kq}, {be, kq + pq}] dD[al, kq] dD[be2, kq], {2, 1}];      (* d/dxi at xi=1 *)
    (* two loops *)
    r[{pj, "i"}] = -(1/2) I2[ext trS[{m, kq, rh, lq, n, lq + pq, rh, kq + pq}, h]/2, {1, 1, 1, 1, 1}];
    r[{pj, "ii"}] = -I2[ext con[v3[{m, pq}, {ga, -lq - pq}, {de, lq}] trS[{n, kq + pq, ga, kq - lq, de, kq}, h]/2], {1, 1, 1, 1, 1}];
    r[{pj, "iii"}] = -I2[ext con[VA v3[{n, -pq}, {al, -kq}, {be2, kq + pq}]] trS[{be, lq + pq, be2, lq - kq}, h]/2, {1, 2, 0, 1, 1}];
    (* counterterm diagrams *)
    r[{pj, "v"}] = 2 (-1/eps) r[{pj, "f1"}];
    tr2 = -h[kq + pq, kq + pq] h[be, be2] + h[be, kq + pq] h[be2, kq + pq];     (* insertion on the k+p line *)
    Ks = -(2/3) tr2; Ke = If[sc === "B", (1/3) (dD[kq + pq, kq + pq] - d4[kq + pq, kq + pq]) d4[be, be2], 0];
    Kf = If[sc === "B", (5/6) tr2 + (1/3) d4[kq + pq, kq + pq] d4[be, be2], 0];
    K1[K_] := If[K === 0, 0, I1[ext con[VA v3[{n, -pq}, {al, -kq}, {be2, kq + pq}]] K, {1, 2}]];
    r[{pj, "vi-s"}] = (1/eps) K1[Ks]; r[{pj, "vi-e"}] = (1/eps) K1[Ke]; r[{pj, "vi-f"}] = K1[Kf];
    r[{pj, "vii0"}] = -I1[ext VA v3[{n, -pq}, {al, -kq}, {be, kq + pq}, h], {1, 1}];      (* ct vertex at nu *)
    r[{pj, "vii-s"}] = -(2/(3 eps)) r[{pj, "vii0"}]; r[{pj, "vii-f"}] = If[sc === "B", (1/6) r[{pj, "vii0"}], 0],
    {pj, {"G", "Q"}}];
   r["Dg"] = Dg; r];
tn[r_, key_] := TNser[r[{"G", key}], r[{"Q", key}], r["Dg"]];
Do[
  Print["=========== scheme ", sc, " ==========="];
  r = run[sc]; R[sc] = r;
  ym = tn[r, "gl"] + tn[r, "gh"];
  Print["one-loop YM (C_A): T = ", out1[ym[[1]]], "   N = ", out1[ym[[2]]]];
  Print["   gluon loop alone N = ", out1[tn[r, "gl"][[2]]], "   ghost alone N = ", out1[tn[r, "gh"][[2]]]];
  f1 = tn[r, "f1"]; Print["one-loop fermion loop (S_2): T = ", out1[f1[[1]]], "   N = ", out1[f1[[2]]]];
  xi = tn[r, "xi"]; Print["d/dxi YM at xi=1 (C_A): T' = ", out1[xi[[1]]], "   N' = ", out1[xi[[2]]]]; TX[sc] = fin1[xi[[1]]];
  tot = {0, 0};
  Do[x = tn[r, key]; y = If[MemberQ[{"i", "ii", "iii"}, key], fin2 /@ x, fin1 /@ x];
   Print["  (", key, ")  T = ", cl[y[[1]]], "    N = ", cl[y[[2]]]]; tot += y,
   {key, {"i", "ii", "iii", "v", "vi-s", "vi-e", "vi-f", "vii-s", "vii-f"}}];
  Print["TOTAL C_A S_2:  T = ", cl[tot[[1]]], "     N = ", cl[tot[[2]]]];
  TOT[sc] = tot,
  {sc, {"N", "B"}}];
Print["=========== comparison ==========="];
Print["T_B - T_N = ", dT = cl[Simplify[TOT["B"][[1]] - TOT["N"][[1]]]], "     N_B - N_N = ", cl[Simplify[TOT["B"][[2]] - TOT["N"][[2]]]]];
Print["author: N_B = 17/(36 eps) - 7/54;  T_B pole -5/(6 eps^2) + 23/(18 eps);  T_N pole -5/(6 eps^2) + 5/(4 eps);  T_B - T_N = 1/(36 eps) + 167/432 - (5/12) Lp"];
Print["z_G = 5/6 times xi d/dxi T_YM(one loop, xi=1) = ", cl[Expand[(5/6) TX["N"]]], ";   L-coefficient of T_B - T_N minus that: ", Simplify[Coefficient[dT /. eps -> Infinity, Lp] - Coefficient[(5/6) TX["N"] /. eps -> Infinity, Lp]]];
Print["z_G^(2)[C_A S_2] = const(T_B - T_N) + N_fin - (5/6) const(T') = ", Simplify[(dT /. {eps -> Infinity, Lp -> 0}) + (TOT["B"][[2]] /. {eps -> Infinity, Lp -> 0}) - (5/6) (TX["N"] /. {eps -> Infinity, Lp -> 0})]];
(* ---- validation that is not a target: RG consistency of the NDR result and the QCD anomalous dimension ----
   Pi_T = 1 + a T1 + a^2 T2 (renormalised, minimal subtraction); mu d/dmu = -2 d/dL; mu da/dmu = -2 b0 a^2, b0 = 11/3 C_A - 2/3 S_2;
   mu dxi/dmu = +2 a z xi, z = (13/6 - xi/2) C_A - 2/3 S_2 (xi_bare = Z_3 xi);  gamma_G = -a z + a^2 gamma_2:
     gamma_2 = -dT2/dL + (z - b0) T1 + z xi dT1/dxi .   C_A S_2 part at xi = 1:  -dT2/dL - 2 t_S - (2/3) t'  must be free of L. *)
tS = fin1[tn[R["N"], "f1"][[1]]] - 2/(3 eps); tp = TX["N"] - 1/(2 eps); T2N = TOT["N"][[1]] /. eps -> Infinity;
gam2 = Simplify[-D[T2N, Lp] - 2 tS - (2/3) tp];
Print["RG check (NDR): gamma_G^(2)[C_A S_2] = ", gam2, "   (L-free; equals -2 x single pole of Z_3: pole of T is ", Coefficient[TOT["N"][[1]], eps, -1] /. Lp -> 0, ");  Larin-Vermaseren hep-ph/9302208 Eq.(8): gamma_3 = ... + (5/2) C_A n_f a^2, n_f = 2 T n_f = S_2  ->  5/2"];
Print["double pole from RG: c22 = c1^2/2 - b0 c1/2 + xi c1 c1'/2 -> C_A S_2: -10/9 + 16/9 + 1/6 = 5/6 = -(double pole of T) : ", -Coefficient[TOT["N"][[1]], eps, -2]];
