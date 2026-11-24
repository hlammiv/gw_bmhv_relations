(* Track M: BMHV three-photon function at (p1,-p1,0), gamma5-odd structure, one and two loops, general xi, massless.
   i Gamma^{mu1 mu2 mu3}(p1,-p1,0) = K eps^{mu1 mu2 mu3 sigma} p1_sigma.
   One loop: units a e Tr Y^3.  Two loops: units a^2 e Tr Y^5.
   In a gauge-invariant abelian theory K = 0 (a zero-momentum photon is a pure gauge); K is (minus) the coefficient of the
   breaking  q_nu i Gamma^{mu nu rho}(p1,q,p3) = Abreak eps^{mu rho alpha beta} p1_alpha p3_beta :  K = Abreak  (trackM.tex Sec. 3). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "m_gen.wl"}]];
t0 = AbsoluteTime[];
res = <||>;
Do[chir = ch;
  {o1, k1} = gen1[3, projEps];
  {tF, tX} = two[3, projEps];
  res[ch] = {o1, k1, tF, tX}, {ch, {1, -1}}];
chir = 1;
cs = -xi/eps; cf = (5 + xi)/6;
show[ch_] := Module[{o1, k1, tF, tX, K1, gF, gX, sct, fct, tot},
   {o1, k1, tF, tX} = res[ch];
   K1 = Kof[fin1[o1]];
   Print["chirality ", If[ch == 1, "R", "L"], ":  one loop K1 = ", cl[K1], "   (O(eps) term: ", cl[Coefficient[Kof[fin1[o1, 1]], eps, 1]], ")"];
   Print["   one-loop kinetic-insertion sum (to O(eps)): ", cl[Kof[fin1[k1, 1]]]];
   gF = Kof[fin2[tF]]; gX = Kof[fin2[tX]];
   sct = Kof[fin1[cs (3 o1 + k1)]]; fct = Kof[fin1[cf k1]];
   Print["   two loops: genuine Feynman part  ", cl[gF]];
   Print["              genuine (1-xi) coeff  ", cl[gX]];
   Print["              singular CT (-xi/eps)(3 vertex + kinetic)  ", cl[sct]];
   Print["              finite CT (5+xi)/6 kinetic                 ", cl[fct]];
   tot = Simplify[gF + (1 - xi) gX + sct + fct];
   Print["   TOTAL K2(xi) = ", cl[tot], "      without the finite counterterm: ", cl[Simplify[tot - fct]]];
   Print["   ratio (K2 without finite CT)/K1 = ", cl[Simplify[(tot - fct)/K1]], ";  finite CT / K1 = ", cl[Simplify[fct/K1]]];
   tot];
tR = show[1]; tL = show[-1];
Print["R + L (gamma5-even; must vanish): ", Simplify[tR + tL], ";  one loop R+L: ", Simplify[fin1[res[1][[1]]] + fin1[res[-1][[1]]]]];
Print["time ", Round[AbsoluteTime[] - t0], " s"];
