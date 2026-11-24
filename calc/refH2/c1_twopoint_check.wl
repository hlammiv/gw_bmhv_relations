(* Validation of the generator on the two-point function (targets confirmed in round 1 by a different script, r2):
   one loop N = -1/3 ; two loops N(xi) = (17+5 xi)/48 with pieces 1/8, -47/144 (1-xi), singular CT -xi/3, finite CT (2/3)(5+xi)/6. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "c0_generator.wl"}]];
pQ = {{1, {"p", "p"}}};
{o1, k1} = gen1[2, pQ];
Print["one loop  p.Pi.p = N p^4:  N = ", cl[fin1[o1]]];
{tF, tX} = two[2, pQ];
cs = -xi/eps; cf = (5 + xi)/6;
Print["two-loop genuine: Feynman ", cl[fin2[tF]], "   (1-xi) coefficient ", cl[fin2[tX]]];
Print["singular CT: ", cl[fin1[cs (2 o1 + k1)]], "    finite CT: ", cl[fin1[cf k1]]];
Print["N(xi) = ", Factor[Simplify[fin2[tF] + (1 - xi) fin2[tX] + fin1[cs (2 o1 + k1)] + fin1[cf k1]]], "     [round 1: (17+5 xi)/48]"];
