(* Track M3, item 2: reading-point (anticommuting gamma5 + one four-dimensional gamma5) blobs at (k,-k,0)
   through O(eps), with the Track M generator calc/trackM/m_gen.wl (refereed; reused unchanged).
   Prescriptions copied verbatim from calc/trackM/m3_ndr_reading.wl and m4_bose_sum.wl.
   Output: coefficients (d0, d1) of K = d0 + d1 eps at -k^2 = 1 for the two-loop blob (Feynman part and
   (1-xi) coefficient) and the one-loop triangle, in Track M units (i Gamma = [i a^L e Tr Y^(2L+1)] K eps p1);
   Track M2 units (calc/trackM2) are K/I.  MSbar (e^{eps gamma_E} per loop). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "trackM", "m_gen.wl"}]];
t0 = AbsoluteTime[];
pos[seq_, v_] := Position[seq, v][[1, 1]];
after[seq_, v_] := 2 pos[seq, v] - 1; before[seq_, v_] := 2 pos[seq, v] - 2;
cyc[seq_, i_] := seq[[Mod[i - 1, Length[seq]] + 1]];
sSym[v_][seq_] := {{1/2, after[seq, v]}, {1/2, before[seq, v]}};
straddled[seq_, v_] := Module[{p = pos[seq, v]}, Sort[{cyc[seq, p - 1], cyc[seq, p + 1]}] === {"A", "B"}];
sOut[v_][seq_] := Module[{p = pos[seq, v]},
   If[! FreeQ[seq, "A"] && straddled[seq, v], {{1/2, after[seq, cyc[seq, p + 1]]}, {1/2, before[seq, cyc[seq, p - 1]]}}, sSym[v][seq]]];
sInt[seq_] := {{1/4, after[seq, "A"]}, {1/4, before[seq, "A"]}, {1/4, after[seq, "B"]}, {1/4, before[seq, "B"]}};
bose[f_][seq_] := Flatten[Table[{#[[1]]/3, #[[2]]} & /@ f[ext[j]][seq], {j, 3}], 1];
co[x_, n_] := Simplify[SeriesCoefficient[x, {eps, 0, n}] /. PolyGamma[2, 1] -> -2 Zeta[3]];
K1e[f_] := Module[{r = Kof[ndr1[3, f]]}, {co[r, -1], co[r, 0], co[r, 1]}];
K2e[f_] := Module[{r = ndr2[3, f]}, {{co[Kof[r[[1]]], -1], co[Kof[r[[1]]], 0], co[Kof[r[[1]]], 1]},
                                       {co[Kof[r[[2]]], -1], co[Kof[r[[2]]], 0], co[Kof[r[[2]]], 1]}}];
show[name_, v_] := Print[name, " -> ", InputForm[v]];
Print["format: one loop {1/eps, eps^0, eps^1};  two loops {Feynman {1/eps, eps^0, eps^1}, (1-xi) coeff {...}}"];
show["1L  vertex slot, reading leg 3 (sym)", K1e[sSym[ext[3]]]];
show["1L  Bose average (sym)             ", K1e[bose[sSym]]];
show["2L  vertex slot, reading leg 3 (sym)", K2e[sSym[ext[3]]]];
show["2L  vertex slot, reading leg 1 (sym)", K2e[sSym[ext[1]]]];
show["2L  vertex slot, reading leg 2 (sym)", K2e[sSym[ext[2]]]];
show["2L  outside, reading leg 3         ", K2e[sOut[ext[3]]]];
show["2L  outside, reading leg 1         ", K2e[sOut[ext[1]]]];
show["2L  outside, reading leg 2         ", K2e[sOut[ext[2]]]];
show["2L  internal vertices (avg)        ", K2e[sInt]];
show["2L  Bose average, vertex slot      ", K2e[bose[sSym]]];
show["2L  Bose average, outside          ", K2e[bose[sOut]]];
Print["time ", Round[AbsoluteTime[] - t0], " s"];
