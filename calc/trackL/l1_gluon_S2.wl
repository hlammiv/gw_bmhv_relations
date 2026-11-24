(* Track L, script 1: gauge-boson two-point function, Feynman gauge, phat = 0.
   (a) one-loop Yang-Mills (gluon + ghost loop): validation of the three-gluon and ghost rules;
   (b) two-loop part with one fermion loop, colour structure C_A S_2 (the C_2 S_2 part is the abelian result of Track H):
       BMHV (scheme "B": fermion traces and external indices four-dimensional, one-loop counterterms of 2004.14398)
       and NDR (scheme "N": everything d-dimensional, MS-bar counterterms, chiral loop = 1/2 Dirac loop).
   Pi^{mu nu} = T (p^mu p^nu - p^2 g^{mu nu}) + N p^mu p^nu.
   Units: one loop i g^2/(16 pi^2); two loops i g^4/(256 pi^4), times the colour factor. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "l_engine.wl"}]];
al = idx[1]; be = idx[2]; al2 = idx[3]; s = idx[4]; mu = idx[8]; nu = idx[9];
e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_, o_ : 0] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, o}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
cl[x_] := Collect[x, {eps, Lp}, Simplify];
TN[G_, Q_, dG_] := Module[{A, B, sol}, sol = First[Solve[{G == dG A + B P2, Q == A P2 + B P2^2}, {A, B}]];
   {Simplify[Normal[Series[-A/P2 /. sol, {eps, 0, 0}]]], Simplify[Normal[Series[(A + B P2)/P2 /. sol, {eps, 0, 0}]]]}];   (* {T, N} *)

run[scheme_] := Module[{ty, ext, dG, pj, vA, vB, r = <||>, t2, t3, tV, t1, num, Kt, c3, vAct},
   ty = If[scheme === "B", pr4, prD]; dG = If[scheme === "B", 4, dd];
   vA = v3D[{mu, Pv}, {al, K}, {be, -K - Pv}];
   Do[
    ext = If[pj === "G", ty[mu, nu], ty[mu, Pv] ty[nu, Pv]];
    num[x_] := toCompM[contractM[ext x]];
    (* one-loop Yang-Mills *)
    r[{pj, "YMgl"}] = -(1/2) wick1[num[vA v3D[{nu, -Pv}, {al, -K}, {be, K + Pv}]], {1, 1}];
    r[{pj, "YMgh"}] = -wick1[num[prD[mu, K + Pv] prD[nu, K]], {1, 1}];
    (* one-loop fermion loop (units S_2) *)
    t1 = (1/2) trM[{mu, K, nu, K + Pv}, ty];
    r[{pj, "one"}] = -wick1[num[t1], {1, 1}];
    (* two loops, C_A S_2 *)
    tV = (1/2) trM[{mu, K + Pv, s, L + Pv, nu, L, s, K}, ty];
    r[{pj, "V"}] = wick2[num[tV], {1, 1, 1, 1, 1}];
    t3 = (1/2) trM[{nu, L + Pv, be, L - K, al, L}, ty];
    (* B1 as written = one position of the three-gluon vertex with BOTH orientations of the fermion loop summed in the colour
       factor.  The two orientations are the same Feynman graph (the two internal gluons are interchangeable), so the
       orientation sum must be halved; with two positions of the three-gluon vertex the total is 1 x B1.  Fixed by QCD
       transversality in scheme N (N = 0 exactly, see output). *)
    r[{pj, "B1"}] = wick2[num[vA t3], {1, 1, 1, 1, 1}];
    t2 = (1/2) trM[{al, L, al2, L - K}, ty];
    r[{pj, "C"}] = -wick2[num[vA v3D[{nu, -Pv}, {al2, -K}, {be, K + Pv}] t2], {2, 1, 1, 0, 1}];
    (* counterterm diagrams *)
    vB = v3D[{nu, -Pv}, {al2, -K}, {be, K + Pv}];
    Kt = If[scheme === "B",
      <|"sing" -> -(2/3) (-pr4[K, K] pr4[al, al2] + pr4[al, K] pr4[al2, K]) + (1/3) h11 pr4[al, al2],
        "fin" -> (5/6) (-pr4[K, K] pr4[al, al2] + pr4[al, K] pr4[al2, K]) + (1/3) pr4[K, K] pr4[al, al2]|>,
      <|"sing" -> -(2/3) (-prD[K, K] prD[al, al2] + prD[al, K] prD[al2, K]), "fin" -> 0|>];
    r[{pj, "E2s"}] = wick1[num[vA vB Kt["sing"]], {2, 1}];
    r[{pj, "E2f"}] = If[scheme === "B", wick1[num[vA vB Kt["fin"]], {2, 1}], 0];
    vAct = If[scheme === "B", v34, v3D][{mu, Pv}, {al, K}, {be, -K - Pv}];
    r[{pj, "E3"}] = -wick1[num[vAct v3D[{nu, -Pv}, {al, -K}, {be, K + Pv}]], {1, 1}],
    {pj, {"G", "Q"}}];
   r["dG"] = dG; r];

Do[
  Print["================ scheme ", sc, " ================"];
  r = run[sc]; dG = r["dG"];
  ym = TN[e1[r[{"G", "YMgl"}] + r[{"G", "YMgh"}]], e1[r[{"Q", "YMgl"}] + r[{"Q", "YMgh"}]], dG];
  Print["one-loop YM (gluon+ghost), units C_A: {T,N} = ", cl /@ ym, "   [known: T = -5/(3 eps) - 31/9 + (5/3) L, N = 0]"];
  f1 = TN[e1[r[{"G", "one"}]], e1[r[{"Q", "one"}]], dG];
  Print["one-loop fermion loop, units S_2: {T,N} = ", cl /@ f1];
  c3s = -2/(3 eps); c3f = If[sc === "B", 1/6, 0];
  pieces = <|
    "V x(-1/2)" -> (TN[e2[-(1/2) r[{"G", "V"}]], e2[-(1/2) r[{"Q", "V"}]], dG]),
    "triangle+3g (two positions; the two loop orientations are one graph)" -> TN[e2[r[{"G", "B1"}]], e2[r[{"Q", "B1"}]], dG],
    "gluon loop with fermion insertion" -> TN[e2[r[{"G", "C"}]], e2[r[{"Q", "C"}]], dG],
    "vertex CT (C_A part)" -> TN[e1[2 (-1/eps) r[{"G", "one"}]], e1[2 (-1/eps) r[{"Q", "one"}]], dG],
    "gluon 2pt CT sing" -> TN[e1[r[{"G", "E2s"}]/eps], e1[r[{"Q", "E2s"}]/eps], dG],
    "gluon 2pt CT fin" -> TN[e1[r[{"G", "E2f"}]], e1[r[{"Q", "E2f"}]], dG],
    "3-gluon CT sing" -> TN[e1[c3s r[{"G", "E3"}]], e1[c3s r[{"Q", "E3"}]], dG],
    "3-gluon CT fin" -> TN[e1[c3f r[{"G", "E3"}]], e1[c3f r[{"Q", "E3"}]], dG]|>;
  tot = {0, 0};
  KeyValueMap[(Print["  ", #1, ":  T = ", cl[#2[[1]]], "   N = ", cl[#2[[2]]]]; tot += #2) &, pieces];
  Print["TOTAL C_A S_2:  T = ", cl[tot[[1]]], "    N = ", cl[tot[[2]]]];
  res[sc] = tot,
  {sc, {"N", "B"}}];
Print["================ comparison ================"];
Print["2504.06080 (SU(2), C_A=2; two-loop divergent gauge-boson self-energy, S_2 part): T_div = (-5/(6 eps^2) + 23/(18 eps)) C_A S_2, N_div = 17/(36 eps) C_A S_2"];
Print["2504.06080 finite counterterm (7/54) S_2 G box G, 2610.38618 -(7/108) C_A S_2:  N_fin = -(7/54) C_A S_2"];
Print["T_B - T_N = ", cl[Simplify[res["B"][[1]] - res["N"][[1]]]], "    N_B - N_N = ", cl[Simplify[res["B"][[2]] - res["N"][[2]]]]];
