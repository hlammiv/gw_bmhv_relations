(* Track M generator.  Adapted from the referee generator calc/refH2/c0_generator.wl (Track H, round 2), on top of
   m_engine.wl (verbatim copy of calc/refH/ref_engine.wl).  Changes with respect to c0_generator.wl:
     (a) CHIRALITY.  c0 takes the gamma5 = +1 block of (gamma^v qslash), i.e. tr[P_R gamma S gamma S ...] = tr[gamma P_L S ...],
         the LEFT-handed loop (irrelevant for the gamma5-even quantities of Track H).  Here the vertex is gammabar^mu P_R, so
         tr[gamma P_R S gamma P_R S ...] = tr[P_L (gamma S)(gamma S)...]: the gamma5 = -1 block.  chir = +1 (right-handed,
         default) or -1 (left-handed) selects the block; checked against explicit projector insertion in m1.
     (b) gamma5-odd projection for the three-photon function at (p,-p,0).
     (c) "NDR with a reading point": d-dimensional gamma algebra with ONE gamma5 = -(i/4!) eps gamma gamma gamma gamma
         (strictly four-dimensional eps) at a chosen slot of the trace.
   Momentum routing (as in c0): string tr[V1 S(q1) V2 S(q2) ...], fermion flow from right to left; the line to the right of
   ext[1] carries k+p up to ext[2].  Hence the photon momentum INCOMING at ext[1] is -p, at ext[2] it is +p, at ext[j>2] zero.
   Rules (referee_report_2.md Sec. 1, re-derived in trackM.tex Sec. 3), measure Exp[eps EulerGamma] d^dk/(i Pi^(d/2)), a = e^2/16pi^2:
     one loop :  i Gamma = i a e^(n-2) Tr Y^n       * ( - Sum_{(n-1)! orderings} Int tr[...] / Prod D )
     two loops:  i Gamma = i a^2 e^(n-2) Tr Y^(n+2) * ( + (1/2) Sum_{(n+1)! orderings} Int Int tr[...] {g + (1-xi) r r/D5} / (Prod D * D5) )
     counterterm diagrams (c: coefficient of psibar i dbar-slash P_R psi,  c': of the vertex term):
                 - Sum_orderings Int { c' n tr[...] + c Sum_lines tr[...] qbar_line^2 / D_line } / Prod D            *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "m_engine.wl"}]];
chir = 1;
ridx = Flatten[Position[Diagonal[PR], 1]]; lidx = Flatten[Position[Diagonal[PL], 1]];
blk[m_] := If[chir == 1, m[[lidx, lidx]], m[[ridx, ridx]]];
lineMom = {kf, kf + pf, lf, lf + pf};
lineSl = sl /@ lineMom;
lineB2 = (# . (eta #)) & /@ lineMom;
vmat[i_Integer] := gm[[i]]; vmat["p"] = sl[pf]; vmat["r"] = sl[kf - lf];
ClearAll[BBm]; BBm[v_, t_, c_] := BBm[v, t, c] = blk[vmat[v] . lineSl[[t]]];
chainTr[vs_, ts_] := Tr[Dot @@ MapThread[BBm[#1, #2, chir] &, {vs, ts}]];

types2[seq_] := Module[{n = Length[seq], pB, pm, pn, base, off},
   pB = Position[seq, "B"][[1, 1]]; pm = Position[seq, ext[1]][[1, 1]]; pn = Position[seq, ext[2]][[1, 1]];
   Table[base = If[j < pB, 3, 1];
    off = If[pm < pn, If[pm <= j < pn, 1, 0], If[pn <= j < pm, 0, 1]];
    base + off, {j, n}]];
types1[seq_] := Module[{n = Length[seq], pm, pn},
   pm = Position[seq, ext[1]][[1, 1]]; pn = Position[seq, ext[2]][[1, 1]];
   Table[1 + If[pm < pn, If[pm <= j < pn, 1, 0], If[pn <= j < pm, 0, 1]], {j, n}]];
idx4[ts_] := Table[Count[ts, t], {t, 4}];
seqs2[next_] := Prepend[#, "A"] & /@ Permutations[Join[{"B"}, ext /@ Range[next]]];
seqs1[next_] := Prepend[#, ext[1]] & /@ Permutations[ext /@ Range[2, next]];

(* ---------------- BMHV (explicit matrices) ---------------- *)
gen2[next_, proj_] := Module[{F = <||>, X = <||>, ts, key, nF, nX},
   Do[ts = types2[seq]; key = idx4[ts];
    nF = Sum[pr[[1]] Sum[eta[[s]] chainTr[seq /. Thread[(ext /@ Range[next]) -> pr[[2]]] /. {"A" -> s, "B" -> s}, ts], {s, 4}], {pr, proj}];
    nX = Sum[pr[[1]] chainTr[seq /. Thread[(ext /@ Range[next]) -> pr[[2]]] /. {"A" -> "r", "B" -> "r"}, ts], {pr, proj}];
    F[key] = Lookup[F, Key[key], 0] + Expand[nF]; X[key] = Lookup[X, Key[key], 0] + Expand[nX],
    {seq, seqs2[next]}];
   <|"F" -> F, "X" -> X|>];
int2sum[assoc_, a5_] := Total[KeyValueMap[int2[toInvariants[#2], Join[#1, {a5}]] &, assoc]];
two[next_, proj_] := Module[{g = gen2[next, proj]}, {(1/2) int2sum[g["F"], 1], (1/2) int2sum[g["X"], 2]}];
gen1[next_, proj_] := Module[{O = <||>, Kk = <||>, ts, key, num},
   Do[ts = types1[seq];
    num = Expand[Sum[pr[[1]] chainTr[seq /. Thread[(ext /@ Range[next]) -> pr[[2]]], ts], {pr, proj}]];
    key = {Count[ts, 1], Count[ts, 2]};
    O[key] = Lookup[O, Key[key], 0] + num;
    Do[With[{k2 = key + If[ts[[j]] == 1, {1, 0}, {0, 1}]}, Kk[k2] = Lookup[Kk, Key[k2], 0] + Expand[num lineB2[[ts[[j]]]]]], {j, Length[ts]}],
    {seq, seqs1[next]}];
   {-Total[KeyValueMap[int1[toInvariants[#2], #1] &, O]], -Total[KeyValueMap[int1[toInvariants[#2], #1] &, Kk]]}];

(* gamma5-odd projection of the three-point function.  eps^{0123} = +1 (tr[g5 g^0 g^1 g^2 g^3] = -4i), so
   eps_{mu1 mu2 mu3 tau} p^tau = P eps_{mu1 mu2 mu3 0} = P LeviCivita3[i,j,k] for spatial indices.  Vertex matrices are gamma^mu (upper). *)
projEps = Flatten[Table[If[Signature[{i, j, k}] == 0, Nothing, {P Signature[{i, j, k}], {i + 1, j + 1, k + 1}}], {i, 3}, {j, 3}, {k, 3}], 2];

(* ---------------- d-dimensional algebra with one four-dimensional gamma5 ---------------- *)
(* tr[g5 g^{a1}...g^{an}] = -4i Sum_{i<j<k<l} (-1)^(i+j+k+l) eps[ai,aj,ak,al] trD[rest]/4   (checked in m1 against explicit matrices) *)
ClearAll[tr5];
tr5[l_List] := 0 /; OddQ[Length[l]] || Length[l] < 4;
tr5[l_List] := tr5[l] = Expand[-I Sum[(-1)^Total[s] eps4 @@ l[[s]] trD[Delete[l, List /@ s]], {s, Subsets[Range[Length[l]], {4}]}]];
(* contraction of the internal d-dimensional index ix[1] *)
ctr5[e_] := FixedPoint[Expand[# //. {sp[ix[i_], ix[i_]] -> d, sp[ix[i_], x_]^2 :> sp[x, x], sp[ix[i_], x_] sp[ix[i_], y_] :> sp[x, y],
        eps4[a___, ix[i_], b___] sp[ix[i_], x_] :> eps4[a, x, b]}] &, Expand[e]] /. eps4[___, ix[_], ___] -> 0;
(* evaluation: momenta symbols Kq,KPq,Lq,LPq,KLq (d-dim scalar products via gram; frame components for eps and for index contractions);
   xi4[m]: external four-dimensional index with value m (gamma^m, upper index) *)
framev[Kq] = kf; framev[KPq] = kf + pf; framev[Lq] = lf; framev[LPq] = lf + pf; framev[KLq] = kf - lf; framev[Pq] = pf;
cov[xi4[m_]] := UnitVector[4, m]; cov[q_] := eta framev[q];
spE[xi4[m_], xi4[n_]] := If[m == n, eta[[m]], 0];
spE[xi4[m_], q_] := framev[q][[m]]; spE[q_, xi4[m_]] := framev[q][[m]];
spE[x_, y_] := vec[x] . gram . vec[y];
eval5[e_] := Expand[e /. eps4[w_, x_, y_, z_] :> Det[{cov[w], cov[x], cov[y], cov[z]}] /. sp[x_, y_] :> spE[x, y]];
lineSym = {Kq, KPq, Lq, LPq};
(* string elements for an ordering: {V1,S1,V2,S2,...}; odd part with gamma5 at slot s (after s elements):
   (1/2) chir (-1)^(s-1) tr5[RotateLeft[E, s]]  (slot 1 = directly after the first vertex matrix, where anticommutation collects P_R) *)
elems[vs_, ts_] := Riffle[vs, lineSym[[ts]]];
odd5[el_, s_] := (1/2) chir (-1)^(s - 1) tr5[RotateLeft[el, Mod[s, Length[el]]]];
(* slots: weights list {{w, s}, ...} *)
ndrnum[el_, slots_] := Sum[sw[[1]] odd5[el, sw[[2]]], {sw, slots}];
projSub[e_, next_] := Sum[pr[[1]] (e /. Thread[(ext /@ Range[next]) -> (xi4 /@ pr[[2]])]), {pr, projEps}];
(* slotfun[seq] -> list of {weight, slot}; seq is the vertex ordering *)
ndr1[next_, slotfun_] := Module[{O = <||>, ts, key, num},
   Do[ts = types1[seq]; key = {Count[ts, 1], Count[ts, 2]};
    num = eval5[projSub[ctr5[ndrnum[elems[seq, ts], slotfun[seq]]], next]];
    O[key] = Lookup[O, Key[key], 0] + num, {seq, seqs1[next]}];
   -Total[KeyValueMap[int1[toInvariants[#2], #1] &, O]]];
ndr2[next_, slotfun_] := Module[{F = <||>, X = <||>, ts, key},
   Do[ts = types2[seq]; key = idx4[ts];
    F[key] = Lookup[F, Key[key], 0] + eval5[projSub[ctr5[ndrnum[elems[seq /. {"A" -> ix[1], "B" -> ix[1]}, ts], slotfun[seq]]], next]];
    X[key] = Lookup[X, Key[key], 0] + eval5[projSub[ctr5[ndrnum[elems[seq /. {"A" -> KLq, "B" -> KLq}, ts], slotfun[seq]]], next]],
    {seq, seqs2[next]}];
   {(1/2) int2sum[F, 1], (1/2) int2sum[X, 2]}];
(* K from the projection: with incoming momentum p1 at leg ext[1] equal to -p (see routing above),
   i Gamma^{mu1 mu2 mu3}(p1,-p1,0) = K eps^{mu1 mu2 mu3 sigma} p1_sigma  =>  eps_{mu1 mu2 mu3 tau} p^tau i Gamma = K (-6)(p1.p) = 6 K p^2 = -6 K  (p^2 = -1) *)
Kof[x_] := -x/6;
