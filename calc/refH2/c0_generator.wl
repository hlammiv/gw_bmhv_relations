(* Referee, round 2.  Generic closed-chiral-loop generator on top of the referee engine of round 1 (calc/refH/ref_engine.wl).
   n-photon function of BMHV chiral QED with external momenta (p, -p, 0, ..., 0), MASSLESS propagators, phat = 0.
   No auxiliary mass, no "d-dimensional minus 4-dimensional numerators": the BMHV amplitude itself is computed.
   Rules (derived in referee_report_2.md, Sec. 1):
     one loop :  i Gamma = i a e^(n-2) Tr Y^n     * ( - Sum_{(n-1)! orderings} Int tr[...] / Prod D )
     two loops:  i Gamma = i a^2 e^(n-2) Tr Y^(n+2) * ( + (1/2) Sum_{(n+1)! orderings} Int Int tr[...] {g + (1-xi) r r/D5} / (Prod D * D5) )
     one-loop counterterm diagrams (coefficient c of  psibar i dbar-slash P_R psi,  c' of the vertex term):
                 - Sum_orderings Int { c' n tr[...] + c Sum_lines tr[...] qbar_line^2 / D_line } / Prod D
   Lines: 1: k, 2: k+p, 3: l, 4: l+p; photon r = k-l (D5). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "refH", "ref_engine.wl"}]];
ridx = Flatten[Position[Diagonal[PR], 1]];
blk[m_] := m[[ridx, ridx]];
lineMom = {kf, kf + pf, lf, lf + pf};
lineSl = sl /@ lineMom;
lineB2 = (# . (eta #)) & /@ lineMom;           (* qbar^2 of each line (all components barred in the frame) *)
vmat[i_Integer] := gm[[i]]; vmat["p"] = sl[pf]; vmat["r"] = sl[kf - lf];
ClearAll[BB]; BB[v_, t_] := BB[v, t] = blk[vmat[v] . lineSl[[t]]];
(* sanity: gamma.slash is block diagonal *)
If[! AllTrue[Flatten[(gm[[1]] . lineSl[[1]])[[ridx, Complement[Range[4], ridx]]]], # === 0 &], Print["block structure wrong"]; Abort[]];
chainTr[vs_, ts_] := Tr[Dot @@ MapThread[BB, {vs, ts}]];

(* line types for a two-loop ordering seq (first element "A"); returns list of line types after each vertex *)
types2[seq_] := Module[{n = Length[seq], pB, pm, pn, base, off},
   pB = Position[seq, "B"][[1, 1]]; pm = Position[seq, ext[1]][[1, 1]]; pn = Position[seq, ext[2]][[1, 1]];
   Table[base = If[j < pB, 3, 1];
    off = If[pm < pn, If[pm <= j < pn, 1, 0], If[pn <= j < pm, 0, 1]];
    base + off, {j, n}]];
types1[seq_] := Module[{n = Length[seq], pm, pn},
   pm = Position[seq, ext[1]][[1, 1]]; pn = Position[seq, ext[2]][[1, 1]];
   Table[1 + If[pm < pn, If[pm <= j < pn, 1, 0], If[pn <= j < pm, 0, 1]], {j, n}]];
idx4[ts_] := Table[Count[ts, t], {t, 4}];

(* projections: list of {weight, {v_1,...,v_next}} *)
(* two-loop: returns <| "F" -> assoc idx->numerator (Feynman part), "X" -> assoc (coefficient of (1-xi)) |> for a projection *)
gen2[next_, proj_] := Module[{seqs, F = <||>, X = <||>, ts, key, vs, nF, nX},
   seqs = Prepend[#, "A"] & /@ Permutations[Join[{"B"}, ext /@ Range[next]]];
   Do[ts = types2[seq]; key = idx4[ts];
    nF = Sum[pr[[1]] Sum[eta[[s]] chainTr[seq /. Thread[(ext /@ Range[next]) -> pr[[2]]] /. {"A" -> s, "B" -> s}, ts], {s, 4}], {pr, proj}];
    nX = Sum[pr[[1]] chainTr[seq /. Thread[(ext /@ Range[next]) -> pr[[2]]] /. {"A" -> "r", "B" -> "r"}, ts], {pr, proj}];
    F[key] = Lookup[F, Key[key], 0] + Expand[nF]; X[key] = Lookup[X, Key[key], 0] + Expand[nX],
    {seq, seqs}];
   <|"F" -> F, "X" -> X|>];
(* external legs are labelled ext[1..next] (ext[1]: momentum p, ext[2]: -p, others 0); vertex matrices by 1..4, "p", "r" *)
wrap[proj_] := proj;
int2sum[assoc_, a5_] := Total[KeyValueMap[int2[toInvariants[#2], Join[#1, {a5}]] &, assoc]];
two[next_, proj_] := Module[{g = gen2[next, wrap[proj]]}, {(1/2) int2sum[g["F"], 1], (1/2) int2sum[g["X"], 2]}];

(* one loop: base and kinetic-insertion sums *)
gen1[next_, proj_] := Module[{seqs, O = <||>, Kk = <||>, ts, key, vs, num, pw = wrap[proj]},
   seqs = Prepend[#, ext[1]] & /@ Permutations[ext /@ Range[2, next]];
   Do[ts = types1[seq];
    num = Expand[Sum[pr[[1]] chainTr[seq /. Thread[(ext /@ Range[next]) -> pr[[2]]], ts], {pr, pw}]];
    key = {Count[ts, 1], Count[ts, 2]};
    O[key] = Lookup[O, Key[key], 0] + num;
    Do[With[{k2 = key + If[ts[[j]] == 1, {1, 0}, {0, 1}]}, Kk[k2] = Lookup[Kk, Key[k2], 0] + Expand[num lineB2[[ts[[j]]]]]], {j, Length[ts]}],
    {seq, seqs}];
   {-Total[KeyValueMap[int1[toInvariants[#2], #1] &, O]], -Total[KeyValueMap[int1[toInvariants[#2], #1] &, Kk]]}];

(* projections for the four-point function Gamma^{mu nu rho sigma}(p,-p,0,0); labels 1=mu, 2=nu, 3=rho, 4=sigma *)
gsum[f_] := Table[{eta[[m]], f[m]}, {m, 4}];
gsum2[f_] := Flatten[Table[{eta[[m]] eta[[r]], f[m, r]}, {m, 4}, {r, 4}], 1];
proj4 = <|
   "pppp" -> {{1, {"p", "p", "p", "p"}}},
   "g12pp" -> gsum[{#, #, "p", "p"} &],
   "ppg34" -> gsum[{"p", "p", #, #} &],
   "g13pp" -> gsum[{#, "p", #, "p"} &],
   "g12g34" -> gsum2[{#1, #1, #2, #2} &],
   "g13g24" -> gsum2[{#1, #2, #1, #2} &]|>;
(* tensor  A1 g12 g34 + A2 (g13 g24 + g14 g23) + B1 p1 p2 g34 + B2 g12 p3 p4 + B3 (p1p3 g24 + p1p4 g23 + p2p3 g14 + p2p4 g13) + E p1p2p3p4, p^2 = s = -1 *)
solve4[v_Association] := Module[{s = -1, A1, A2, B1, B2, B3, EE, sol},
   sol = Solve[{
      v["g12g34"] == 16 A1 + 8 A2 + 4 s B1 + 4 s B2 + 4 s B3 + s^2 EE,
      v["g13g24"] == 4 A1 + 20 A2 + s B1 + s B2 + 10 s B3 + s^2 EE,
      v["pppp"] == s^2 A1 + 2 s^2 A2 + s^3 B1 + s^3 B2 + 4 s^3 B3 + s^4 EE,
      v["g12pp"] == 4 s A1 + 2 s A2 + s^2 B1 + 4 s^2 B2 + 4 s^2 B3 + s^3 EE,
      v["ppg34"] == 4 s A1 + 2 s A2 + 4 s^2 B1 + s^2 B2 + 4 s^2 B3 + s^3 EE,
      v["g13pp"] == s A1 + 5 s A2 + s^2 B1 + s^2 B2 + 7 s^2 B3 + s^3 EE}, {A1, A2, B1, B2, B3, EE}];
   {A1, A2, B1, B2, B3, EE} /. First[sol]];
