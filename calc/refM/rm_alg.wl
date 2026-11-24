(* Referee, Track M: gamma algebra, averaging, diagram generator.  Written from scratch.
   Differences from the author's code (calc/trackM/m_gen.wl + m_engine.wl):
   - Dirac algebra: explicit 8x8 matrices in D = 6 = 4+2 dimensions (tensor products of Pauli matrices), BMHV gamma5 = i g0 g1 g2 g3,
     full vertex matrices gammabar^mu.P_R and full D-dimensional propagator numerators with explicit evanescent momentum
     components (k has one, l has two).  No block reduction, no "effective four-dimensional" shortcut: evanescent components
     are carried through and it is CHECKED that they drop out (BMHV) or they are kept (reading-point prescriptions).
   - contractions over the 2 explicit evanescent directions + (d-6) spectator directions (exact: a spectator gamma^e commutes
     through X up to (-1)^deg X).
   - averaging of the 3 barred transverse directions over the d-1 transverse ones: sequential single-vector sphere averages
     (Beta/Dirichlet moments), not the pairing/Weingarten linear system.
   - own momentum routing / ordering generator, own counterterm insertions (explicit matrix qslash.qbarslash.P_R.qslash).
   Conventions: metric (+,-,-,-,-,-), eps^{0123}=+1, tr[g5 g^mu g^nu g^rho g^sigma] = -4 i eps^{mu nu rho sigma}.
   Feynman rules: vertex i e Y gammabar^mu P_R, fermion i qslash/q^2, photon -i (g - (1-xi) r r/r^2)/r^2, closed loop -1.
     one loop : i Gamma = i a e^(n-2) Tr Y^n     * ( - Sum_{cyclic orderings} Int tr[...]/Prod D )
     two loops: i Gamma = i a^2 e^(n-2) Tr Y^(n+2) * ( (1/2) Sum_{orderings} IntInt tr[...]{g + (1-xi) r r/D5}/(Prod D D5) )
     counterterm c psibar i dbarslash P_R psi on a line q:  qslash -> qslash.qbarslash.P_R.qslash, one more power of D_q, weight +c
     counterterm c' on a vertex: weight c'  (both inside the one-loop bracket, i.e. with the overall minus sign)
   (derived in referee_report.md, Sec. A.0; they coincide with the author's rules.) *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "rm_int.wl"}]];
sx = PauliMatrix[1]; sy = PauliMatrix[2]; sz = PauliMatrix[3]; i2 = IdentityMatrix[2];
EE = {KroneckerProduct[sx, i2, i2], KroneckerProduct[sy, i2, i2], KroneckerProduct[sz, sx, i2], KroneckerProduct[sz, sy, i2], KroneckerProduct[sz, sz, sx], KroneckerProduct[sz, sz, sy]};
eta6 = {1, -1, -1, -1, -1, -1};
gm6 = Join[{EE[[1]]}, I EE[[2 ;;]]];      (* gm6[[mu+1]] = gamma^mu, mu = 0..5 *)
id8 = IdentityMatrix[8];
g5 = I gm6[[1]] . gm6[[2]] . gm6[[3]] . gm6[[4]];
PR = (id8 + g5)/2; PL = (id8 - g5)/2;
tr4[m_] := Tr[m]/2;    (* normalised to tr 1 = 4 *)
sl[v_] := Sum[eta6[[i]] v[[i]] gm6[[i]], {i, 6}];
slbar[v_] := Sum[eta6[[i]] v[[i]] gm6[[i]], {i, 4}];
(* frame: pp = P^2; evanescent components kh, lh1, lh2 *)
kf = {k0, k1, 0, 0, kh, 0}; lf = {l0, l1, l2, 0, lh1, lh2}; pf = {P, 0, 0, 0, 0, 0};
lineMom = {kf, kf + pf, lf, lf + pf};

(* ---------- averaging: rank-3 projector in N transverse dimensions, sequential sphere averages ----------
   kT = sqrt(A) u,  lT = (B/A) kT + s w,  w unit, w.u = 0, s^2 = C - B^2/A.   t = u.Pi.u ~ Beta(3/2,(N-3)/2).
   In the (N-1)-space orthogonal to u:  u.Pi.w = sqrt(t(1-t)) w3,   w.Pi.w = w1^2+w2^2+(1-t) w3^2,
   (w1^2+w2^2, w3^2, rest) ~ Dirichlet(1, 1/2, (N-4)/2). *)
ClearAll[avgR];
avgR[0, 0, 0] = 1;
avgR[i_, j_, m_] := avgR[i, j, m] = Module[{a, b, c, e, r},
    a = AA tt; b = BB tt + sA sS uu w3; c = BB^2/AA tt + 2 BB/sA sS uu w3 + sS^2 (w12 + (1 - tt) w3^2);
    e = Expand[a^i b^j c^m];
    e = Total[Function[rl, Module[{g = rl[[1, 1]], be = rl[[1, 2]], h = rl[[1, 3]]},
         If[OddQ[g], 0, rl[[2]] (tt (1 - tt))^(h/2) Pochhammer[1/2, g/2] Pochhammer[1, be]/Pochhammer[(NN - 1)/2, g/2 + be]]]] /@ CoefficientRules[e, {w3, w12, uu}]];
    e = Expand[e];
    e = Total[(#[[2]] Pochhammer[3/2, #[[1, 1]]]/Pochhammer[NN/2, #[[1, 1]]]) & /@ CoefficientRules[e, {tt}]];
    e = Expand[e /. sS^n_ /; EvenQ[n] :> (CC - BB^2/AA)^(n/2) /. sA^n_ /; EvenQ[n] :> AA^(n/2)];
    r = Together[e];
    If[! FreeQ[r, sS | sA] || ! PolynomialQ[Numerator[r], {AA, BB, CC}] || ! FreeQ[Denominator[r], AA | BB | CC], Print["avgR failed ", {i, j, m}]; Abort[]];
    Collect[Expand[r], {AA, BB, CC}, Together]];
toInvR = {AA -> kp^2/pp - kk, BB -> kp lp/pp - kl, CC -> lp^2/pp - ll};

(* frame polynomial -> invariants -> average -> polynomial in kk,ll,kl,kp,lp,pp.  hatMode: "none" aborts if evanescent comps survive *)
toInvariantsR[poly_, hatMode_ : "none"] := Module[{e = Expand[poly], r},
   If[e === 0, Return[0]];
   If[hatMode === "none" && ! FreeQ[e, kh | lh1 | lh2], Print["evanescent momentum components present in a BMHV numerator"]; Abort[]];
   e = Expand[e /. l2^n_ /; EvenQ[n] :> (cq - l1^2)^(n/2)];
   e = Expand[e /. lh2^n_ /; EvenQ[n] :> (chq - lh1^2)^(n/2)];
   If[! FreeQ[e, l2 | lh2], Print["odd power of l2/lh2"]; Abort[]];
   e = Expand[e /. {l1 -> bq/k1, lh1 -> bhq/kh}];
   e = Expand[e /. {k1^n_ /; EvenQ[n] :> aq^(n/2), kh^n_ /; EvenQ[n] :> ahq^(n/2)}];
   If[! FreeQ[e, k1 | kh], Print["odd power of k1/kh"]; Abort[]];
   e = Expand[e /. {ahq -> AA - aq, bhq -> BB - bq, chq -> CC - cq}];
   e = Expand[e /. {k0 -> kp/P, l0 -> lp/P}];
   e = Expand[e /. P^n_ /; EvenQ[n] :> pp^(n/2)];
   If[! FreeQ[e, P], Print["odd power of P"]; Abort[]];
   e = Together[e];
   If[! PolynomialQ[Numerator[e], {aq, bq, cq, AA, BB, CC}] || ! FreeQ[Denominator[e], aq | bq | cq | AA | BB | CC], Print["not polynomial in invariants"]; Abort[]];
   r = CoefficientRules[Expand[e], {aq, bq, cq}];
   Expand[Total[(#[[2]] avgR @@ #[[1]]) & /@ r] /. toInvR /. NN -> d - 1]];

(* ---------- orderings and routing ----------
   string tr[V1 S1 V2 S2 ...]; line S_j follows vertex V_j.  Momentum of the line before a vertex = momentum after + incoming.
   incoming: ext[1]: -p, ext[2]: +p, ext[j>2]: 0, "A": k-l, "B": l-k.
   => line j is l-type if the nearest of {A,B} at or before j (cyclically) is A, k-type if B; it carries +p iff the nearest
      of {ext[1],ext[2]} at or before j is ext[1]. *)
back[seq_, j_, set_] := Module[{n = Length[seq], i = j}, While[! MemberQ[set, seq[[Mod[i - 1, n] + 1]]], i--]; seq[[Mod[i - 1, n] + 1]]];
ltypes[seq_] := Table[If[FreeQ[seq, "A"], 1, If[back[seq, j, {"A", "B"}] === "A", 3, 1]] + If[back[seq, j, {ext[1], ext[2]}] === ext[1], 1, 0], {j, Length[seq]}];
ord2[next_] := Prepend[#, "A"] & /@ Permutations[Join[{"B"}, ext /@ Range[next]]];
ord1[next_] := Prepend[#, ext[1]] & /@ Permutations[ext /@ Range[2, next]];
cnt[ts_] := Table[Count[ts, t], {t, 4}];
mdot[ms_] := Fold[Expand[#1 . #2] &, First[ms], Rest[ms]];

(* ---------- BMHV ---------- *)
vB[mu_Integer] := If[mu <= 3, gm6[[mu + 1]] . PR, 0 id8];
vB["p"] := slbar[pf] . PR; vB["r"] := slbar[kf - lf] . PR;
ClearAll[blkB, blkCT];
blkB[v_, t_] := blkB[v, t] = Expand[vB[v] . sl[lineMom[[t]]]];
blkCT[v_, t_] := blkCT[v, t] = Expand[vB[v] . sl[lineMom[[t]]] . slbar[lineMom[[t]]] . PR . sl[lineMom[[t]]]];
trB[vs_, ts_] := tr4[mdot[MapThread[blkB, {vs, ts}]]];
(* proj: list of {weight, {index for ext[1], ext[2], ...}} *)
assign[seq_, idx_] := seq /. ext[j_] :> idx[[j]];
bmhv2[next_, proj_] := Module[{F = <||>, X = <||>, ts, key},
   Do[ts = ltypes[seq]; key = cnt[ts];
    F[key] = Lookup[F, Key[key], 0] + Expand[Sum[pr[[1]] Sum[eta6[[al + 1]] trB[assign[seq, pr[[2]]] /. {"A" -> al, "B" -> al}, ts], {al, 0, 5}], {pr, proj}]];
    X[key] = Lookup[X, Key[key], 0] + Expand[Sum[pr[[1]] trB[assign[seq, pr[[2]]] /. {"A" -> "r", "B" -> "r"}, ts], {pr, proj}]],
    {seq, ord2[next]}];
   {(1/2) Total[KeyValueMap[int2[toInvariantsR[#2], Join[#1, {1}]] &, F]], (1/2) Total[KeyValueMap[int2[toInvariantsR[#2], Join[#1, {2}]] &, X]]}];
(* one loop: {plain, sum of kinetic counterterm insertions with unit coefficient}; both carry the overall minus sign *)
bmhv1[next_, proj_] := Module[{O = <||>, Kk = <||>, ts, key, vs},
   Do[ts = ltypes[seq]; key = cnt[ts][[1 ;; 2]];
    O[key] = Lookup[O, Key[key], 0] + Expand[Sum[pr[[1]] trB[assign[seq, pr[[2]]], ts], {pr, proj}]];
    Do[With[{k2 = key + If[ts[[j]] == 1, {1, 0}, {0, 1}]},
      Kk[k2] = Lookup[Kk, Key[k2], 0] + Expand[Sum[pr[[1]] (vs = assign[seq, pr[[2]]]; tr4[mdot[Table[If[i == j, blkCT[vs[[i]], ts[[i]]], blkB[vs[[i]], ts[[i]]]], {i, Length[ts]}]]]), {pr, proj}]]], {j, Length[ts]}],
    {seq, ord1[next]}];
   {-Total[KeyValueMap[int1[toInvariantsR[#2], #1] &, O]], -Total[KeyValueMap[int1[toInvariantsR[#2], #1] &, Kk]]}];
(* epsilon projection: i Gamma^{mu1 mu2 mu3}(p1,-p1,0) = K eps^{mu1 mu2 mu3 sigma} p1_sigma, p1 = incoming at ext[1] = -p = (-P,0,0,0):
   Gamma^{ijk} = K eps^{ijk0} (-P) = K P eps^{0ijk};  Sum_{ijk} P sig(ijk) Gamma^{ijk} = 6 K P^2 = -6 K  (P^2 = -1). *)
projEpsR = ({P Signature[#], #} & /@ Permutations[{1, 2, 3}]);
KofR[x_] := -x/6;

(* ---------- anticommuting gamma5 moved to one slot, there four-dimensional (g5 = i g0g1g2g3), everything else D-dimensional ----------
   elements E = (V1,S1,V2,S2,...); gamma5 after s elements, weight (1/2)(-1)^(s-1)  (s=1: P_R directly after V1) *)
vN[mu_Integer] := gm6[[mu + 1]]; vN["r"] := sl[kf - lf]; vN["p"] := sl[pf]; vN["one"] := id8;
trN[vs_, ts_, s_] := Module[{el = Riffle[vN /@ vs, sl /@ lineMom[[ts]]], n},
   n = Length[el]; (1/2) (-1)^(s - 1) tr4[mdot[Insert[el, g5, Mod[s, n] + 1]]]];
(* internal contraction: explicit alpha = 0..5, plus (d-6) spectator directions: gamma^e X gamma_e = (-1)^deg(X) X, deg X = gammas strictly between A and B *)
feynN[vs_, ts_, s_] := Module[{pB = Position[vs, "B"][[1, 1]], deg},
   deg = 2 (pB - 1) - 1;    (* A at position 1: elements S1 V2 ... S_{pB-1} *)
   Sum[eta6[[al + 1]] trN[vs /. {"A" -> al, "B" -> al}, ts, s], {al, 0, 5}] + (d - 6) (-1)^deg trN[vs /. {"A" -> "one", "B" -> "one"}, ts, s]];
ndr2R[next_, proj_, slotfun_] := Module[{F = <||>, X = <||>, ts, key},
   Do[ts = ltypes[seq]; key = cnt[ts];
    F[key] = Lookup[F, Key[key], 0] + Expand[Sum[pr[[1]] Sum[sw[[1]] feynN[assign[seq, pr[[2]]], ts, sw[[2]]], {sw, slotfun[seq]}], {pr, proj}]];
    X[key] = Lookup[X, Key[key], 0] + Expand[Sum[pr[[1]] Sum[sw[[1]] trN[assign[seq, pr[[2]]] /. {"A" -> "r", "B" -> "r"}, ts, sw[[2]]], {sw, slotfun[seq]}], {pr, proj}]],
    {seq, ord2[next]}];
   {(1/2) Total[KeyValueMap[int2[toInvariantsR[#2, "hat"], Join[#1, {1}]] &, F]], (1/2) Total[KeyValueMap[int2[toInvariantsR[#2, "hat"], Join[#1, {2}]] &, X]]}];
ndr1R[next_, proj_, slotfun_] := Module[{O = <||>, ts, key},
   Do[ts = ltypes[seq]; key = cnt[ts][[1 ;; 2]];
    O[key] = Lookup[O, Key[key], 0] + Expand[Sum[pr[[1]] Sum[sw[[1]] trN[assign[seq, pr[[2]]], ts, sw[[2]]], {sw, slotfun[seq]}], {pr, proj}]], {seq, ord1[next]}];
   -Total[KeyValueMap[int1[toInvariantsR[#2, "hat"], #1] &, O]]];
