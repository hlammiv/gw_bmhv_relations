(* Referee Track M: anticommuting gamma5 moved to one slot of the closed loop and made four-dimensional there.
   Explicit D=6 matrices (g5 = i g0g1g2g3 at the slot, all other gammas and momenta D-dimensional, spectator directions exact),
   own generator.  K measured at the zero-momentum leg 3.  Units as in rm2 (k = K/I). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "rm_alg.wl"}]];
t0 = AbsoluteTime[];
ps[seq_, v_] := Position[seq, v][[1, 1]];
aft[seq_, v_] := 2 ps[seq, v] - 1; bef[seq_, v_] := 2 ps[seq, v] - 2;
cy[seq_, i_] := seq[[Mod[i - 1, Length[seq]] + 1]];
sAft[v_][seq_] := {{1, aft[seq, v]}}; sBef[v_][seq_] := {{1, bef[seq, v]}};
sSymR[v_][seq_] := {{1/2, aft[seq, v]}, {1/2, bef[seq, v]}};
(* "outside": when the internal photon encloses the reading vertex alone, gamma5 is moved out of that vertex correction *)
sOutR[v_][seq_] := Module[{p = ps[seq, v]},
   If[! FreeQ[seq, "A"] && Sort[{cy[seq, p - 1], cy[seq, p + 1]}] === {"A", "B"},
    {{1/2, aft[seq, cy[seq, p + 1]]}, {1/2, bef[seq, cy[seq, p - 1]]}}, sSymR[v][seq]]];
boseR[f_][seq_] := Flatten[Table[{#[[1]]/3, #[[2]]} & /@ f[ext[j]][seq], {j, 3}], 1];
k1v[f_] := cl[KofR[fin1[ndr1R[3, projEpsR, f]]]/I];
k2v[f_] := Module[{r = ndr2R[3, projEpsR, f]}, {cl[KofR[Normal[Series[r[[1]] Exp[-2 eps Lp], {eps, 0, 0}]]]/I], cl[KofR[Normal[Series[r[[2]] Exp[-2 eps Lp], {eps, 0, 0}]]]/I]}];
Print["one loop: reading at leg 3: g^nu g5 ", k1v[sAft[ext[3]]], ", g5 g^nu ", k1v[sBef[ext[3]]], ", symmetric ", k1v[sSymR[ext[3]]], ";  at leg 1: ", k1v[sSymR[ext[1]]], ";  at leg 2: ", k1v[sSymR[ext[2]]], ";  Bose average: ", k1v[boseR[sSymR]]];
Print["two loops {Feynman part, (1-xi) coefficient}, full Laurent series (poles/logs would show):"];
run[name_, f_] := Module[{r = k2v[f]}, Print[name, r, "    (", Round[AbsoluteTime[] - t0], " s)"]; r];
run["  vertex slot, symmetric, reading leg 3: ", sSymR[ext[3]]];
run["  vertex slot, g^nu g5,   reading leg 3: ", sAft[ext[3]]];
run["  vertex slot, symmetric, reading leg 1: ", sSymR[ext[1]]];
run["  vertex slot, symmetric, reading leg 2: ", sSymR[ext[2]]];
run["  outside,     reading leg 3:            ", sOutR[ext[3]]];
run["  outside,     reading leg 1:            ", sOutR[ext[1]]];
run["  outside,     reading leg 2:            ", sOutR[ext[2]]];
Print["time ", Round[AbsoluteTime[] - t0], " s;  memory ", Round[MaxMemoryUsed[]/10^6], " MB"];
