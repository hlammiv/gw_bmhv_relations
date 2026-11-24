(* Track M: Bose symmetrisation over the reading leg, and bookkeeping of the anomaly over the three legs.
   K is always measured at the zero-momentum leg 3; "reading at leg j" for j = 1,2,3 therefore gives the three coefficients
   (anomaly seen at a leg when the reading point is at the same leg / at another leg). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "m_gen.wl"}]];
pos[seq_, v_] := Position[seq, v][[1, 1]];
after[seq_, v_] := 2 pos[seq, v] - 1; before[seq_, v_] := 2 pos[seq, v] - 2;
cyc[seq_, i_] := seq[[Mod[i - 1, Length[seq]] + 1]];
sSym[v_][seq_] := {{1/2, after[seq, v]}, {1/2, before[seq, v]}};
straddled[seq_, v_] := Module[{p = pos[seq, v]}, Sort[{cyc[seq, p - 1], cyc[seq, p + 1]}] === {"A", "B"}];
sOut[v_][seq_] := Module[{p = pos[seq, v]},
   If[! FreeQ[seq, "A"] && straddled[seq, v], {{1/2, after[seq, cyc[seq, p + 1]]}, {1/2, before[seq, cyc[seq, p - 1]]}}, sSym[v][seq]]];
bose[f_][seq_] := Flatten[Table[{#[[1]]/3, #[[2]]} & /@ f[ext[j]][seq], {j, 3}], 1];
K2v[f_] := Module[{r = ndr2[3, f]}, {cl[Kof[fin2[r[[1]]]]], cl[Kof[fin2[r[[2]]]]]}];
k1 = cl[Kof[fin1[ndr1[3, bose[sSym]]]]];
Print["one loop, Bose-symmetrised reading point: K1 = ", k1, "   [BMHV: 4 I/3]"];
Print["two loops {Feynman part, (1-xi) coefficient}:"];
Print["  vertex slot,  reading at leg 2: ", K2v[sSym[ext[2]]]];
Print["  outside slot, reading at leg 2: ", K2v[sOut[ext[2]]]];
Print["  vertex slot,  Bose-symmetrised: ", K2v[bose[sSym]], "   [expected (16 I + 0 + 0)/3]"];
Print["  outside slot, Bose-symmetrised: ", K2v[bose[sOut]], "   [expected (4 I - 2 I - 2 I)/3 = 0]"];
(* anomaly-free charge assignments: is Tr Y^5 constrained? *)
tr[y_, n_] := Total[y^n];
sm = Join[ConstantArray[2/3, 3], ConstantArray[-1/3, 3], {-1}, ConstantArray[-1/6, 6], ConstantArray[1/2, 2]];
Print["SM hypercharges, one generation, all fields as right-handed: Tr Y, Tr Y^3, Tr Y^5 = ", tr[sm, #] & /@ {1, 3, 5}];
y5 = {1, 5, -7, -8, 9};
Print["charges {1,5,-7,-8,9}: Tr Y, Tr Y^3, Tr Y^5 = ", tr[y5, #] & /@ {1, 3, 5}];
Print["four charges with Tr Y = 0: Tr Y^3 = ", Factor[tr[{a, b, c, -a - b - c}, 3]], "  => vector-like pairs, all odd traces vanish"];
