(* Referee: one projection of the BMHV four-photon function Gamma^{mu nu rho sigma}(p,-p,0,0), one and two loops, general xi.
   usage: wolframscript -file c2_fourphoton_proj.wl <projection name>;  writes c2_<name>.m = {o1, k1 (to O(eps), with Lp), tF, tX (to O(eps^0), with Lp)}, reduced in the kernel
   (the raw series have unsimplified coefficients and are too large to store). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "c0_generator.wl"}]];
pj = Last[$ScriptCommandLine];
If[! KeyExistsQ[proj4, pj], Print["unknown projection ", pj]; Exit[1]];
t0 = AbsoluteTime[];
{o1, k1} = gen1[4, proj4[pj]];
{tF, tX} = two[4, proj4[pj]];
red[x_] := Collect[Expand[x], {eps, Lp}, Simplify];
Put[{red[fin1[o1, 1]], red[fin1[k1, 1]], red[fin2[tF]], red[fin2[tX]]}, FileNameJoin[{DirectoryName[$InputFileName], "c2_" <> pj <> ".m"}]];
Print[pj, " done in ", Round[AbsoluteTime[] - t0], " s"];
