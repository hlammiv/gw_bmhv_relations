(* Referee Track M: BMHV three-photon function at (p1,-p1,0), gamma5-odd structure, one and two loops, general xi.
   i Gamma^{mu1 mu2 mu3}(p1,-p1,0) = K eps^{mu1 mu2 mu3 sigma} p1_sigma;  printed: K in units [i a e Tr Y^3] (one loop), [i a^2 e Tr Y^5] (two loops),
   so the author's k_L = -i K... i.e. i Gamma = - a^L e Tr Y k_L eps p1 with k_L = K/I. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "rm_alg.wl"}]];
t0 = AbsoluteTime[];
{oL, kL} = bmhv1[3, projEpsR];
Print["one loop: k1 = ", cl[KofR[fin1[oL, 1]]/I], "   kinetic-insertion sum (unit coefficient): ", cl[KofR[fin1[kL, 1]]/I]];
{tF, tX} = bmhv2[3, projEpsR];
Print["two-loop diagrams, Feynman part, full Laurent series: ", cl[KofR[Normal[Series[tF Exp[-2 eps Lp], {eps, 0, 0}]]]/I]];
Print["two-loop diagrams, (1-xi) coefficient, full Laurent series: ", cl[KofR[Normal[Series[tX Exp[-2 eps Lp], {eps, 0, 0}]]]/I]];
cs = -xi/eps; cf = (5 + xi)/6;
sv = KofR[fin1[cs 3 oL]]/I; sk = KofR[fin1[cs kL]]/I;
Print["singular CT: 3 vertex insertions ", cl[sv], ";  kinetic insertions ", cl[sk], ";  sum ", cl[Simplify[sv + sk]]];
fct = KofR[fin1[cf kL]]/I;
Print["finite CT (5+xi)/6 on the three lines: ", cl[fct]];
tot = Simplify[KofR[fin2[tF]]/I + (1 - xi) KofR[fin2[tX]]/I + sv + sk + fct];
Print["k2 total = ", tot, ";   without finite CT = ", Factor[Simplify[tot - fct]]];
Print["kinetic CT with free coefficient c: k2 = ", Factor[Simplify[tot - fct + c KofR[fin1[kL]]/I]], "  => k2 = 0 iff c = ", c /. First[Solve[Simplify[tot - fct + c KofR[fin1[kL]]/I] == 0, c]]];
Print["time ", Round[AbsoluteTime[] - t0], " s"];
