(* Where the gamma5-odd closed trace first enters at two loops: the fermion-photon vertex at zero photon momentum
   with the external photon attached to a closed fermion loop (triangle subdiagram joined to the open line by two
   photons).  Charge structure Y_i^2 Tr(Y^3).  BMHV: all loop numerators 4-dimensional, explicit 4x4 matrices,
   full trace with P_R (gamma5-even AND gamma5-odd parts).
   V^mu = (i e^5/(256 pi^4)) Y_i^2 Tr(Y^3) [ x gammabar^mu + y pbar^mu pbarslash/pbar^2 ] P_R . *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "h_engine.wl"}]];
s0 = IdentityMatrix[2]; sx = PauliMatrix[1]; sy = PauliMatrix[2]; sz = PauliMatrix[3];
gm = {KroneckerProduct[sz, s0], KroneckerProduct[I sy, sx], KroneckerProduct[I sy, sy], KroneckerProduct[I sy, sz]};
Print["Clifford check: ", Table[gm[[i]] . gm[[j]] + gm[[j]] . gm[[i]] == 2 If[i == j, eta[[i]], 0] IdentityMatrix[4], {i, 4}, {j, 4}] // Flatten // Union];
g5 = I gm[[1]] . gm[[2]] . gm[[3]] . gm[[4]]; PR = (IdentityMatrix[4] + g5)/2;
sl[v_] := Sum[eta[[i]] v[[i]] gm[[i]], {i, 4}];
pv = {P, 0, 0, 0};
(* The vertex is gammabar P_R: the projector stands directly AFTER each vertex matrix.  (First version of this
   script put a single projector after the last propagator, which is the left-handed loop: S P_R = P_L S;
   found by the referee.  That flips the sign of the gamma5-odd part.) *)
PL = (IdentityMatrix[4] - g5)/2;
T[ord_, mu_, rho_, sig_, pj_] := If[ord === "A",
   Tr[gm[[rho]] . pj . sl[lv - kv] . gm[[sig]] . pj . sl[lv] . gm[[mu]] . pj . sl[lv]],
   Tr[gm[[rho]] . pj . sl[lv - kv] . gm[[mu]] . pj . sl[lv - kv] . gm[[sig]] . pj . sl[lv]]];
Mmat[ord_, mu_, proj_] := Sum[eta[[rho]] eta[[sig]] (gm[[rho]] . sl[kv + pv] . gm[[sig]] . PR) T[ord, mu, rho, sig, proj], {rho, 4}, {sig, 4}];
run[proj_] := Module[{GA, GB, QA, QB, G, Q, x, y},
   GA = Expand[Sum[eta[[mu]] Tr[gm[[mu]] . Mmat["A", mu, proj]], {mu, 4}]]; QA = Expand[P Tr[sl[pv] . Mmat["A", 1, proj]]];
   GB = Expand[Sum[eta[[mu]] Tr[gm[[mu]] . Mmat["B", mu, proj]], {mu, 4}]]; QB = Expand[P Tr[sl[pv] . Mmat["B", 1, proj]]];
   G = -(wick2[GA, {2, 1, 2, 0, 1}] + wick2[GB, {2, 1, 1, 0, 2}]);
   Q = -(wick2[QA, {2, 1, 2, 0, 1}] + wick2[QB, {2, 1, 1, 0, 2}]);
   G = Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (G /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
   Q = Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (Q /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
   {x, y} /. First[Solve[{G == 8 x + 2 y, Q == 2 P2 (x + y)}, {x, y}]] // Simplify];
vR = run[PR]; vL = run[PL];
Print["right-handed loop (P_R after each vertex): {x,y} = ", Collect[vR, {eps, Lp}, Simplify]];
Print["left-handed loop  (P_L after each vertex): {x,y} = ", Collect[vL, {eps, Lp}, Simplify]];
Print["gamma5-even part (R+L)/2 = ", Simplify[(vR + vL)/2], "  (Furry: must vanish);   gamma5-odd part (R-L)/2 = ", Collect[Simplify[(vR - vL)/2], {eps, Lp}, Simplify]];
Print["paper 2109.11042, two-loop vertex divergence: -(i e^5/(256 pi^4)) (Y^2)^{ij} Tr(Y^3)/eps gammabar^mu P_R, i.e. x_div = -1/eps"];
