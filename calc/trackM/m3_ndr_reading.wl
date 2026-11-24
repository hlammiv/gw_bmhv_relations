(* Track M: the same three-photon function at (p1,-p1,0) with ANTICOMMUTING gamma5 and a reading point.
   All P_R are anticommuted to one slot of the trace; there the single gamma5 is the four-dimensional one
   (gamma5 = -(i/4!) eps gamma gamma gamma gamma, d-dimensional algebra for everything else).  Vertices gamma^mu (external indices
   four-dimensional), propagators and the internal photon d-dimensional.  MS-bar counterterms of this scheme are symmetric
   (kinetic + vertex, -xi/eps) and cancel identically in a closed loop (3 vertices - 3 lines), so K2 = genuine two-loop diagrams.
   Leg 3 (ext[3]) carries zero momentum.  If the reading point is NOT at leg 3, leg 3 is a vector vertex and K must vanish
   identically (check of the machinery).  If it is at leg 3, K is the anomaly coefficient at the reading vertex.
   Units: one loop a e Tr Y^3, two loops a^2 e Tr Y^5 (K defined as in m2: i Gamma = [i a e Tr Y^3] K eps p1). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "m_gen.wl"}]];
t0 = AbsoluteTime[];
pos[seq_, v_] := Position[seq, v][[1, 1]];
after[seq_, v_] := 2 pos[seq, v] - 1; before[seq_, v_] := 2 pos[seq, v] - 2;
cyc[seq_, i_] := seq[[Mod[i - 1, Length[seq]] + 1]];
(* prescriptions *)
sAfter[v_][seq_] := {{1, after[seq, v]}};
sBefore[v_][seq_] := {{1, before[seq, v]}};
sSym[v_][seq_] := {{1/2, after[seq, v]}, {1/2, before[seq, v]}};
(* "outside": if the internal photon straddles the reading vertex alone (one-loop vertex correction on it), gamma5 is anticommuted
   out of that subdiagram: directly after the photon vertex following it / directly before the one preceding it / average.  Else symmetric at the vertex. *)
straddled[seq_, v_] := Module[{p = pos[seq, v]}, Sort[{cyc[seq, p - 1], cyc[seq, p + 1]}] === {"A", "B"}];
sOut[v_, mode_][seq_] := Module[{p = pos[seq, v]},
   If[! FreeQ[seq, "A"] && straddled[seq, v],
    Switch[mode,
     "after", {{1, after[seq, cyc[seq, p + 1]]}},
     "before", {{1, before[seq, cyc[seq, p - 1]]}},
     "sym", {{1/2, after[seq, cyc[seq, p + 1]]}, {1/2, before[seq, cyc[seq, p - 1]]}}],
    sSym[v][seq]]];
(* reading point at an internal photon vertex (two loops only) *)
sInt[seq_] := {{1/4, after[seq, "A"]}, {1/4, before[seq, "A"]}, {1/4, after[seq, "B"]}, {1/4, before[seq, "B"]}};
K1v[f_] := cl[Kof[fin1[ndr1[3, f]]]];
K2v[f_] := Module[{r = ndr2[3, f]}, {cl[Kof[fin2[r[[1]]]]], cl[Kof[fin2[r[[2]]]]]}];
Print["one loop, reading at leg 3 (zero momentum): after ", K1v[sAfter[ext[3]]], ", before ", K1v[sBefore[ext[3]]], ", symmetric ", k1s = K1v[sSym[ext[3]]]];
Print["one loop, reading at leg 1 (must vanish):   after ", K1v[sAfter[ext[1]]], ", before ", K1v[sBefore[ext[1]]], ";  at leg 2: symmetric ", K1v[sSym[ext[2]]]];
rep[name_, f_] := Module[{r = K2v[f]}, Print[name, ": Feynman part ", r[[1]], ",  (1-xi) coeff ", r[[2]], "   [ratio to one-loop K(read at leg 3) = ", cl[Simplify[r[[1]]/k1s]], ", ", cl[Simplify[r[[2]]/k1s]], "]"]; r];
Print["two loops:"];
rep["reading at leg 1, symmetric (must vanish)       ", sSym[ext[1]]];
rep["reading at leg 1, outside/sym (must vanish)     ", sOut[ext[1], "sym"]];
rA = rep["reading at leg 3, gamma^nu gamma5              ", sAfter[ext[3]]];
rB = rep["reading at leg 3, gamma5 gamma^nu              ", sBefore[ext[3]]];
rS = rep["reading at leg 3, symmetric (Larin vertex)     ", sSym[ext[3]]];
rep["reading at leg 3, gamma5 outside, after         ", sOut[ext[3], "after"]];
rep["reading at leg 3, gamma5 outside, before        ", sOut[ext[3], "before"]];
rO = rep["reading at leg 3, gamma5 outside, symmetric     ", sOut[ext[3], "sym"]];
rep["reading at the internal photon vertices (avg)   ", sInt];
Print["Larin: Z5 = 1 - 4 C_F a_s  <->  1 - 4 a Y^2 on the reading vertex adds -4 K1(read) = ", cl[-4 k1s], " to the symmetric-vertex result: ", cl[Simplify[rS[[1]] - 4 k1s]]];
Print["time ", Round[AbsoluteTime[] - t0], " s"];
