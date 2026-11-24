(* Referee engine for Track L.  Does not read anything in calc/trackL.
   Integrals: the referee engine of Track H (calc/refH/ref_engine.wl): momentum space, negative indices via the
   Chetyrkin-Kataev-Tkachov one-loop formula, triangle rule; no Schwinger parameters, no dimension shifts.
   BMHV: 4-dimensional (barred) components of loop momenta transverse to p are a rank-3 subspace of the d-1 transverse
   directions; monomials in kbar_perp^2, kbar_perp.lbar_perp, lbar_perp^2 are replaced by their O(d-1) averages.
   New here: a small mixed tensor algebra (dD = d-dimensional metric pairing, d4 = 4-dimensional pairing), written by the
   referee, used for three-gluon vertices and (path "C") for gamma5-even traces; path "X" uses explicit 4x4 matrices with
   the full P_R instead.  Family: D1=-k^2, D2=-(k+p)^2, D3=-l^2, D4=-(l+p)^2, D5=-(k-l)^2; -p^2 = 1; phat = 0. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "refH", "ref_engine.wl"}]];
ClearAll[dD, d4, mu, kq, lq, pq];
SetAttributes[{dD, d4}, Orderless];
dD[a_Plus, b_] := dD[#, b] & /@ a;  d4[a_Plus, b_] := d4[#, b] & /@ a;
dD[c_?NumericQ a_, b_] := c dD[a, b]; d4[c_?NumericQ a_, b_] := c d4[a, b];
dD[0, _] := 0; d4[0, _] := 0;
cRules = {dD[mu[i_], mu[i_]] -> d, d4[mu[i_], mu[i_]] -> 4,
   dD[mu[i_], x_]^2 :> dD[x, x], d4[mu[i_], x_]^2 :> d4[x, x],
   dD[mu[i_], x_] dD[mu[i_], y_] :> dD[x, y], d4[mu[i_], x_] dD[mu[i_], y_] :> d4[x, y], d4[mu[i_], x_] d4[mu[i_], y_] :> d4[x, y]};
con[e_] := FixedPoint[Expand[# //. cRules] &, Expand[e]];
(* gamma5-even trace of a list of indices / vectors with pairing h; tr 1 = 4 *)
ClearAll[trS];
trS[{}, _] = 4; trS[l_List, _] := 0 /; OddQ[Length[l]];
trS[l_List, h_] := trS[l, h] = Expand[Sum[(-1)^j h[l[[1]], l[[j]]] trS[Delete[l, {{1}, {j}}], h], {j, 2, Length[l]}]];
(* three-gluon vertex without g f^{abc}; legs {index, incoming momentum}, colour order = leg order *)
v3[{m1_, k1_}, {m2_, k2_}, {m3_, k3_}, h_ : dD] := h[m1, m2] h[m3, k1 - k2] + h[m2, m3] h[m1, k2 - k3] + h[m3, m1] h[m2, k3 - k1];
(* scalars -> invariants *)
gramR = {dD[kq, kq] -> kk, dD[kq, lq] -> kl, dD[kq, pq] -> kp, dD[lq, lq] -> ll, dD[lq, pq] -> lp, dD[pq, pq] -> pp};
barR = {d4[pq, x_] :> dD[pq, x], d4[kq, kq] -> kp^2/pp - aq, d4[kq, lq] -> kp lp/pp - bq, d4[lq, lq] -> lp^2/pp - cq};
toScal[e_] := Module[{x = Expand[e /. barR /. gramR /. pp -> -1], r},
   If[! FreeQ[x, mu | dD | d4], Print["uncontracted: ", Union[Cases[x, _mu | _dD | _d4, Infinity]]]; Abort[]];
   r = CoefficientRules[x, {aq, bq, cq}];
   Expand[Total[(#[[2]] avg @@ #[[1]]) & /@ r] /. toInv /. NN -> d - 1 /. pp -> -1]];
I2[e_, a_] := int2[toScal[con[e]], a];
I1[e_, a_] := int1[toScal[con[e]], a];
(* ---- path X: frame evaluation with explicit matrices ---- *)
khl = ka l1 - BBs; lhat2 = l1^2 + l2^2 - CCs;      (* khat2 = ka^2 - AAs is defined in ref_engine *)
fr[v_] := Expand[Coefficient[v, kq] kf + Coefficient[v, lq] lf + Coefficient[v, pq] pf];
hatdot[u_, v_] := Coefficient[u, kq] Coefficient[v, kq] khat2 + (Coefficient[u, kq] Coefficient[v, lq] + Coefficient[u, lq] Coefficient[v, kq]) khl + Coefficient[u, lq] Coefficient[v, lq] lhat2;
(* components (contravariant) of a contracted tensor whose open indices mu[i] are all barred; asg = {i -> component} *)
comp[e_, asg_] := e /. {d4[mu[i_], mu[j_]] :> If[(i /. asg) == (j /. asg), eta[[i /. asg]], 0],
     d4[mu[i_], v_] :> fr[v][[i /. asg]], dD[mu[i_], _] :> (Print["d-dim open index"]; Abort[]),
     d4[u_, v_] :> fr[u] . (eta fr[v]), dD[u_, v_] :> fr[u] . (eta fr[v]) + hatdot[u, v]};
toInvX[poly_] := Module[{e = Expand[poly], r},
   e = Expand[e /. l2^n_ /; EvenQ[n] :> (cq - l1^2)^(n/2)];
   If[! FreeQ[e, l2], Print["odd power of l2"]; Abort[]];
   e = Expand[e /. l1 -> bq/ka]; e = Expand[e /. ka^n_ /; EvenQ[n] :> aq^(n/2)];
   If[! FreeQ[e, ka], Print["odd power of ka"]; Abort[]];
   e = Expand[e /. {k0 -> kp/P, l0 -> lp/P}]; e = Expand[e /. P^n_ /; EvenQ[n] :> pp^(n/2)];
   If[! FreeQ[e, P], Print["odd power of P"]; Abort[]];
   e = Expand[Together[e /. pp -> -1]];
   If[! PolynomialQ[e, {aq, bq, cq}], Print["not polynomial in a,b,c"]; Abort[]];
   r = CoefficientRules[e, {aq, bq, cq}];
   Expand[Total[(#[[2]] avg @@ #[[1]]) & /@ r] /. {AAs -> AA, BBs -> BB, CCs -> CC} /. toInv /. NN -> d - 1 /. pp -> -1]];
(* output *)
TNser[G_, Q_, Dg_] := {(G + Q)/(Dg - 1), Q};      (* Pi = T (p p - p^2 g) + N p p, -p^2 = 1 *)
out2[x_] := cl[fin2[x]]; out1[x_] := cl[fin1[x]];
