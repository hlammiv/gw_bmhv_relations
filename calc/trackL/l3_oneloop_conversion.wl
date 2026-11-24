(* Track L, script 3: one-loop ingredients of the BMHV <-> NDR conversion in the gauge sector.
   (a) fermion-loop three-gluon function at (p,-p,0): i Gamma^{abc} = g f^{abc} a S_2 * v^{mu nu rho},
       v = c1 g^{mu nu} p^rho + c2 g^{nu rho} p^mu + c3 g^{rho mu} p^nu + c4 p^mu p^nu p^rho/p^2 ;  tree: (2,-1,-1,0).
   (b) xi-derivative of the one-loop Yang-Mills gluon self-energy at xi = 1. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "l_engine.wl"}]];
mu = idx[1]; nu = idx[2]; rho = idx[3]; al = idx[4]; be = idx[5]; al2 = idx[6];
e1[x_, o_ : 0] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, o}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
cl[x_] := Collect[x, {eps, Lp}, Simplify];
three[scheme_] := Module[{ty, dG, L3, pjs, vals, c1, c2, c3, c4, gen, eqs},
   ty = If[scheme === "B", pr4, prD]; dG = If[scheme === "B", 4, dd];
   L3 = (1/2) trM[{mu, K, nu, K + Pv, rho, K + Pv}, ty];
   pjs = {ty[mu, nu] ty[rho, Pv], ty[nu, rho] ty[mu, Pv], ty[rho, mu] ty[nu, Pv], ty[mu, Pv] ty[nu, Pv] ty[rho, Pv]};
   vals = Table[e1[wick1[toCompM[contractM[pj L3]], {1, 2}], 1], {pj, pjs}];
   gen = c1 ty[mu, nu] ty[rho, Pv] + c2 ty[nu, rho] ty[mu, Pv] + c3 ty[rho, mu] ty[nu, Pv] + c4 ty[mu, Pv] ty[nu, Pv] ty[rho, Pv]/P2;
   eqs = Table[(contractM[pj gen] /. {pr4[Pv, Pv] -> P2, prD[Pv, Pv] -> P2}), {pj, pjs}];
   Simplify[Normal[Series[{c1, c2, c3, c4} /. First[Solve[Thread[eqs == vals], {c1, c2, c3, c4}]], {eps, 0, 0}]]]];
vN = three["N"]; vB = three["B"];
Print["three-gluon function (c1,c2,c3,c4), tree = (2,-1,-1,0):"];
Print["  NDR : ", cl /@ vN]; Print["  BMHV: ", cl /@ vB]; Print["  BMHV - NDR: ", Simplify[vB - vN]];
Print["  BMHV + finite counterterm (1/6) S_GGG - NDR: ", Simplify[vB - vN + (1/6) {2, -1, -1, 0}], "   in units of the tree vertex: x3 = ", Simplify[(vB - vN + (1/6) {2, -1, -1, 0})[[1]]/2]];
Print["  [gauge two-point function: BMHV + (S_2/6)(5 S_GG - G d^2 G) - NDR = (5/6) S_GG, i.e. z_G = 5/6 (l1 output: T_B = 13/9, N_B = -1/3, T_N = 10/9)]"];
(* (b) d/dxi of the YM gluon loop at xi = 1:  + Int' V V k_al k_al2 /((-k^2)^2 (-(k+p)^2)) *)
ymx = Table[Module[{ext = If[pj === "G", prD[idx[8], idx[9]], prD[idx[8], Pv] prD[idx[9], Pv]]},
    e1[wick1[toCompM[contractM[ext v3D[{idx[8], Pv}, {al, K}, {be, -K - Pv}] v3D[{idx[9], -Pv}, {al2, -K}, {be, K + Pv}] prD[al, K] prD[al2, K]]], {2, 1}]]], {pj, {"G", "Q"}}];
sol = First[Solve[{ymx[[1]] == dd A + B P2, ymx[[2]] == A P2 + B P2^2}, {A, B}]];
Print["d/dxi of one-loop YM gluon self-energy at xi=1 (units C_A): T' = ", dT = cl[Simplify[Normal[Series[-A/P2 /. sol, {eps, 0, 0}]]]], "   N' = ", Simplify[Normal[Series[(A + B P2)/P2 /. sol, {eps, 0, 0}]]], "   [pole expected +1/(2 eps) from Z_3 = (13/6 - xi/2) C_A]"];
Print["composition for the C_A S_2 gluon self-energy: (5/6) * T' = ", cl[Expand[(5/6) dT]]];
Print["  l1: T_B - T_N = 1/(36 eps) + 167/432 - (5/12) L;  after the finite counterterm (adds N_fin = -7/54 to T_B):  z_G^(2)[C_A S_2] = 167/432 - 7/54 - (5/6) T'_fin = ", Simplify[167/432 - 7/54 - (5/6) (dT /. {eps -> Infinity, Lp -> 0})]];
