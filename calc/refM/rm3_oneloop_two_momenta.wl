(* Referee Track M: does K (amplitude at (p1,-p1,0)) equal the coefficient of the Ward-identity breaking with TWO independent momenta?
   One-loop test, method independent of the special kinematic point:
     T^{mu rho}(p1,q) = q_nu i Gamma^{mu nu rho}(p1,q,p3),  p3 = -p1-q, all incoming, generic p1, q (random integers, exact arithmetic).
   Exact algebra first: for the contracted vertex between lines qa (left) and qb (right), qa = qb + q,
       qa-slash q-slash P_R qb-slash = qa^2 P_R qb-slash - qb^2 qa-slash P_L  +  EVANESCENT REMAINDER.
   The first two terms are two-point integrals (one independent momentum each): no gamma5-odd part.  The remainder is computed as
   (full - two terms) with explicit 8x8 matrices; it is checked to vanish for khat = 0.  Since it is evanescent, only the UV pole of
   the integral contributes at eps -> 0, so the integrand may be Taylor expanded in the external momenta with an auxiliary mass
   (order lambda^2; all terms logarithmically divergent):
       Int [dk] (khat^2)^s kbar^{mu1..mu2r} / (k^2-M^2)^(r+s+2) -> (1/eps) (d-4)(d-2)..(d-6+2s) {gbar pairings} / (d(d+2)..(d+2(r+s)-2)).
   Expected if the special-point argument is right:  T^{mu rho} = K eps^{mu rho nu sigma} q_nu p1_sigma, K = (4 I/3) [i a e Tr Y^3]. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "rm_alg.wl"}]];
SeedRandom[20261117];
kv = {k0, k1, k2, k3, kh, 0};
pad[v_] := Join[v, {0, 0}];
dot6[u_, v_] := Sum[eta6[[i]] u[[i]] v[[i]], {i, 6}];
(* pole-times-evanescent factor of a monomial k0^a0 k1^a1 k2^a2 k3^a3 kh^(2s) / Delta^n, Delta = k^2 - M^2 *)
tad[{a0_, a1_, a2_, a3_, h_}, n_] := Module[{as = {a0, a1, a2, a3}, r, s},
   If[Or @@ OddQ[as] || OddQ[h], Return[0]];
   r = Total[as]/2; s = h/2;
   If[2 r + 2 s - 2 n != -4, Print["not log divergent ", {as, h, n}]; Abort[]];
   If[s == 0, Print["non-evanescent term"]; Abort[]];
   (-1)^s (Times @@ MapThread[(#1 - 1)!! #2^(#1/2) &, {as, eta6[[1 ;; 4]]}]) (-2) Product[2 j, {j, 1, s - 1}]/Product[4 + 2 j, {j, 0, r + s - 1}]];
Tmat[p1_, q_] := Module[{P1 = pad[p1], Q = pad[q], P3, res, ords},
   P3 = -P1 - Q;
   (* {qa, qb, position of the contracted vertex}: ordering 1: V^mu S(k-p1) [q] S(k-p1-q) V^rho S(k);  ordering 2: V^mu S(k-p1) V^rho S(k+q) [q] S(k) *)
   Table[
    Module[{num, ev, tot = 0, lines, e, den},
     Do[
      If[o == 1,
       lines = {kv - lam P1, kv - lam P1 - lam Q, kv};
       ev = gm6[[mu + 1]] . PR . (sl[lines[[1]]] . (lam slbar[Q]) . PR . sl[lines[[2]]] - dot6[lines[[1]], lines[[1]]] PR . sl[lines[[2]]] + dot6[lines[[2]], lines[[2]]] sl[lines[[1]]] . PL) . gm6[[rho + 1]] . PR . sl[lines[[3]]],
       lines = {kv - lam P1, kv + lam Q, kv};
       ev = gm6[[mu + 1]] . PR . sl[lines[[1]]] . gm6[[rho + 1]] . PR . (sl[lines[[2]]] . (lam slbar[Q]) . PR . sl[lines[[3]]] - dot6[lines[[2]], lines[[2]]] PR . sl[lines[[3]]] + dot6[lines[[3]], lines[[3]]] sl[lines[[2]]] . PL)];
      num = Expand[tr4[ev]];
      If[! (Expand[num /. kh -> 0] === 0), Print["remainder not evanescent"]; Abort[]];
      (* 1/Prod(q_i^2 - M^2): each = 1/(Dl + x_i), x_i = 2 lam k.v + lam^2 v^2; expand to lam^2 *)
      den = Product[Module[{v = Coefficient[l, lam], x}, x = 2 lam dot6[kv, v] + lam^2 dot6[v, v]; iD - x iD^2 + x^2 iD^3], {l, lines}];
      e = Coefficient[Expand[num den], lam, 2];
      tot += Total[(#[[2]] tad[#[[1, 1 ;; 5]], #[[1, 6]]]) & /@ CoefficientRules[e, {k0, k1, k2, k3, kh, iD}]],
      {o, 2}];
     tot], {mu, 0, 3}, {rho, 0, 3}]];
eps4up[i_, j_, k_, l_] := Signature[{i, j, k, l}];
Do[Module[{p1 = RandomInteger[{-7, 7}, 4], q = RandomInteger[{-7, 7}, 4], T, ref},
   T = Tmat[p1, q];   (* bracket: i Gamma = i a e Tr Y^3 (- Sum Int tr/Prod D) = i a e Tr Y^3 (+ Sum Int tr/Prod q^2), three propagators: Prod D = - Prod q^2 *)
   ref = Table[Sum[eps4up[mu, rho, nu, si] (eta6[[nu + 1]] q[[nu + 1]]) (eta6[[si + 1]] p1[[si + 1]]), {nu, 0, 3}, {si, 0, 3}], {mu, 0, 3}, {rho, 0, 3}];
   Print["p1 = ", p1, ", q = ", q, ":  T^{mu rho} / (eps^{mu rho nu sigma} q_nu p1_sigma) = ", Union[Flatten[MapThread[If[#2 == 0, If[#1 === 0, Nothing, "MISMATCH"], #1/#2] &, {T, ref}, 2]]],
    "   [special point: K = 4 I/3]"]], {3}];
