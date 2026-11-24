(* Referee: BMHV four-photon function Gamma^{mu nu rho sigma}(p,-p,0,0) at one and two loops, general xi, massless, no auxiliary mass.
   Combines the six projections written by c2_fourphoton_proj.wl.
   Gauge invariance (abelian: a zero-momentum photon is a pure gauge; verified for QED with the same generator in c4) requires the
   renormalised function to vanish at this point, so
       i Gamma_loops + i 8 c S^{mu nu rho sigma} = 0,   S = g12 g34 + g13 g24 + g14 g23,   for the counterterm  c (Abar^2)^2.
   The loop sum must therefore be a constant times S: no pole, no log, no other tensor.  c = -A/8.
   Units: one loop a e^2 Tr Y^4, two loops a^2 e^2 Tr Y^6. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "c0_generator.wl"}]];
cs = -xi/eps; cf = (5 + xi)/6;
Do[{o1[pj], k1[pj], tF[pj], tX[pj]} = Get[FileNameJoin[{DirectoryName[$InputFileName], "c2_" <> pj <> ".m"}]], {pj, Keys[proj4]}];
f0[x_] := Normal[Series[x, {eps, 0, 0}]];
asc[f_] := AssociationMap[f, Keys[proj4]];
sh[name_, f_] := Module[{r = solve4[asc[f]]}, Print[name, ": {A1,A2,B1,B2,B3,E} = ", cl /@ Simplify[r]]; r];
Print["---- one loop ----"];
r1 = sh["one loop", (o1[#] /. eps -> 0) &];
Print["   => c1 = -A/8 = ", -r1[[1]]/8, "   [2109.11042 eq:Sfct1L and 2312.11291 Eq:Sfct_1-Loop: +1/12]"];
Print["---- two loops ----"];
rF = sh["genuine, Feynman part      ", tF[#] &];
rX = sh["genuine, (1-xi) coefficient", tX[#] &];
rS = sh["singular CT (-xi/eps)(4 vertex + kinetic)", f0[cs (4 o1[#] + k1[#])] &];
rf = sh["finite CT (5+xi)/6 kinetic  ", f0[cf k1[#]] &];
tot = Simplify[rF + (1 - xi) rX + rS + rf];
Print["TOTAL {A1,A2,B1,B2,B3,E} = ", cl /@ tot];
Print["   => c2(xi) = -A/8 = ", Factor[-tot[[1]]/8], "     [2312.11291 Eq:Sfct_2-Loop: -(3/2)(5+xi)/6 (1/8) = ", Factor[-(3/2) (5 + xi)/6/8], ";  2109.11042 eq:Sfct2L (xi=1): +3/8]"];
Print["   at xi=1: pieces of c2: genuine ", -rF[[1]]/8, ", singular CT ", -rS[[1]]/8 /. xi -> 1, ", finite CT ", -rf[[1]]/8 /. xi -> 1, ", total ", -tot[[1]]/8 /. xi -> 1];
Print["raw projections (two-loop total, eps poles and Lp kept): ", asc[cl[Simplify[tF[#] + (1 - xi) tX[#] + f0[cs (4 o1[#] + k1[#])] + f0[cf k1[#]]]] &]];
Print["raw projections, genuine Feynman part alone: ", asc[cl[tF[#]] &]];
