(* Track J4, step 1: the nested ("insertion-loop outermost") two-loop mode rule.

   Rule (see derivation/trackB/trackB_twoloop_rule.tex, Sec. 3):
     For every subrenormalised Ward-violation term with one hat insertion qhat_j^2 on an open line j,
     route the loop momenta so that line j carries only the outer momentum q.  Integrate the other loop
     in d dimensions at fixed q (BMHV, exact in eps, one-loop massless bubble at p = 0).  Integrate the
     outer loop over its four-dimensional components at FIXED MODE MASS mu = |qhat| (all outer lines then
     carry mass mu).  This gives G(mu^2) = Sum_j c_j(eps) (mu^2)^(-j eps), j = 0 (counterterm / one-loop
     terms), j = 1 (inner d-dim loop).  The hat (mode) integral is then done with the generalised mode lemma
         Int d^n qhat G = G(0) - Sum_j c_j/(1+j)  + O(eps),  G(0) = 0,
     (n = -2 eps; j = 0 is the one-loop "massless minus infinitely heavy mode" rule).
     Counterterm-breaking diagrams with no hat insertion (cf * Fmis) are dropped: they cancel exactly
     against the leading-power soft region of the rainbow h22 class (checked separately in j2).
   Literal recipe for comparison: weights 1 instead of 1/(1+j).

   Targets (2312.11291 Eq. (2-Loop-STIBreaking), reproduced by calc/trackH/h5 with the massless IBP engine):
     Y^4:      x = -xi(17+3xi)/(24 eps) - (3xi^2+519xi+4558)/1440
     Y^2TrY^2: x = (153+4xi+3xi^2)/(720 eps) + (471xi^2-92xi+1221)/43200
   Nothing in this file uses the two-loop massless engine wick2.  Only h_engine's trace routine (trG,
   contract) and its one-loop Schwinger routine wick1 are reused (for the inner bubble). *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "trackH", "h_engine.wl"}]];

(* ---------- integrand definitions: identical to calc/trackH/h5_general_xi.wl (ward[], "G" projector) ---------- *)
pv = {P, 0, 0, 0}; gx = 1 - xi;
comp[K] = kv; comp[L] = lv; comp[Pv] = pv; comp[KP] = kv + pv; comp[LP] = lv + pv; comp[mL] = -lv; comp[KL] = kv - lv; comp[LK] = lv - kv;
r = idx[1]; s = idx[2];
un5[j_] := UnitVector[5, j]; un2[j_] := UnitVector[2, j];
phx[terms_, ss_, kk_, uv_] := Flatten[Table[{t, {gx t[[1]], t[[2]] /. ss -> kk, t[[3]] + uv}}, {t, terms}], 1];
toC[expr_] := expr /. pr[a_, b_] :> mdot[comp[a], comp[b]];
cs = -xi/eps; cf = (5 + xi)/6;
pf[list_] := toC[contract[trG[Join[{idx[9]}, list /. mu -> idx[9]]], 4]];
photonCT[] := Module[{A, B, kb2x},
   A = (2/(3 eps)) mdot[kv, kv] + h11/(3 eps) + mdot[kv, kv]/3; B = -2/(3 eps); kb2x = mdot[kv, kv];
   {{-A, "g", 0}, {-B, "kk", 0}, {-2 gx (A + B kb2x), "kk", 1}, {-gx^2 (A kb2x + B kb2x^2), "kk", 2}}];

(* ---------- nested evaluation ---------- *)
(* outer four-dimensional integral  Int d^Do Q/pi^(Do/2) (Q^2)^m (Q^2+mu2)^(-c), Do = 4 - 2 dl, mu2 = 1 *)
outerI[m_, c_] := Gamma[m + 2 - dl] Gamma[c - m - 2 + dl]/(Gamma[2 - dl] Gamma[c]);
(* integrand polynomial in PP (= qbar^2, Minkowski), MP (= -q^2 = mu2 - qbar^2), mu2 -> 1;
   tag jj marks the power of MP^(-eps) *)
outerInt[expr_] := Module[{e, terms},
   e = Expand[expr /. PP -> -QQ];   (* qbar^2 = -Q^2 (Euclidean) ; MP = Q^2 + 1 *)
   If[e === 0, Return[0]];
   terms = If[Head[e] === Plus, List @@ e, {e}];
   Total[Map[Function[tm, Module[{m = Exponent[tm, QQ], c = -Exponent[tm, MP], j = Exponent[tm, jj], co},
       co = tm/(QQ^m MP^(-c) jj^j);
       If[! FreeQ[co, QQ | MP | jj], Print["bad term ", tm]; Abort[]];
       co cc[j] outerI[m, c + j eps]]], terms]]];
(* scalar factors: the inner bubble result comes as polynomial in P and mp2 (= -q^2), with mp2^(-eps) stripped *)
inner[num_, {A_, B_}] := Module[{w}, w = wick1[num, {A, B}];
   If[w === 0, 0, Expand[Exp[eps EulerGamma] (w /. B0 -> (Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps])) /. mp2 -> MP]]];
evenP[x_] := Module[{y = Expand[x]}, If[Expand[y - (y /. P -> -P)] =!= 0, Print["odd powers of P!"]; Abort[]];
   Expand[y /. P -> Sqrt[PP]]];
(* two-loop term: num (polynomial in kv, lv, P), index vector a on lines k, k+p, l, l+p, k-l; insertion type *)
nested[num_, a_List, ins_] := Module[{n0, nn, A, B, aout, res},
   n0 = Expand[num /. P -> 0];
   Switch[ins,
    "h11", nn = n0 /. Thread[kv -> {-P, 0, 0, 0}] /. Thread[lv -> kv]; A = a[[3]] + a[[4]]; B = a[[5]]; aout = a[[1]] + a[[2]],
    "h22", nn = n0 /. Thread[lv -> {-P, 0, 0, 0}]; A = a[[1]] + a[[2]]; B = a[[5]]; aout = a[[3]] + a[[4]],
    "hKL", nn = n0 /. Thread[kv -> lv + {P, 0, 0, 0}] /. Thread[lv -> kv]; A = a[[3]] + a[[4]]; B = a[[1]] + a[[2]]; aout = a[[5]]];
   res = inner[nn, {A, B}];
   If[res === 0, Return[0]];
   (* insertion qhat^2 = -mu2 = -1 ; outer propagators MP^(-aout) ; inner MP^(-eps) -> jj *)
   outerInt[evenP[res] (-1) MP^(-aout) jj]];
(* one-loop term (lines k, k+p), numerator may contain h11 (= -mu2) *)
nested1[num_, a_List] := Module[{n0},
   n0 = Expand[num /. P -> 0 /. Thread[kv -> {P, 0, 0, 0}] /. h11 -> -1];
   outerInt[evenP[n0] MP^(-a[[1]] - a[[2]])]];
tr2n[terms_, ins_] := Sum[t[[1]] nested[pf[t[[2]]], t[[3]], ins], {t, terms}];
tr1n[terms_, extra_] := Sum[t[[1]] nested1[pf[t[[2]]] extra, t[[3]]], {t, terms}];

(* ---------- the Ward-violation terms with a hat insertion (h5 ward[], same term lists) ---------- *)
t1 = phx[{{1, {r, mu, r}, {1, 2}}}, r, K, un2[1]];
X1 = -tr1n[t1, h11];
Fdef = 2 (-tr1n[Map[{#[[1]], #[[2]], #[[3]] + un2[2]} &, t1], h11 mdot[kv, kv]]);
ct = photonCT[];
PX = -Sum[nested1[c[[1]] pf[If[c[[2]] === "g", {r, mu, r}, {K, mu, K}]] h11, {2 + c[[3]], 2}], {c, ct}];
Rr11 = tr2n[phx[phx[{{1, {r, mu, s, LP, s, KP, r}, {1, 3, 0, 1, 1}}, {1, {r, KP, s, LP, s, mu, r}, {1, 3, 0, 1, 1}}}, r, K, un5[1]], s, KL, un5[5]], "h11"];
Rr22 = tr2n[phx[phx[{{1, {r, KP, s, mu, s, KP, r}, {1, 2, 0, 2, 1}}}, r, K, un5[1]], s, KL, un5[5]], "h22"];
Cc11 = tr2n[phx[phx[{{1, {s, mL, r, KL, s, mu, r}, {1, 2, 1, 1, 1}}}, r, K, un5[1]], s, LP, un5[4]], "h11"];
CcKL = tr2n[phx[phx[{{1, {s, mL, r, mu, s, KP, r}, {1, 1, 1, 1, 2}}}, r, K, un5[1]], s, LP, un5[4]], "hKL"];
Cc22 = tr2n[phx[phx[{{1, {s, mu, r, KL, s, KP, r}, {1, 1, 2, 1, 1}}}, r, K, un5[1]], s, LP, un5[4]], "h22"];
vpt = {{1, {r, mu, s}, {r, L, s, LK}, 0}, {gx, {K, mu, s}, {K, L, s, LK}, 1}, {gx, {r, mu, K}, {r, L, K, LK}, 1}, {gx^2, {K, mu, K}, {K, L, K, LK}, 2}};
VP = Sum[t[[1]] nested[toC[contract[trG[Join[{idx[9]}, t[[2]] /. mu -> idx[9]]] (-1/2) trG[t[[3]]], 4]], {2 + t[[4]], 2, 1, 0, 1}, "h11"], {t, vpt}];

(* ---------- G(mu) = Sum_j cc[j] c_j ; apply the lemma ---------- *)
lim[x_] := Module[{y = Simplify[Normal[Series[x, {dl, 0, 0}]]]}, If[! FreeQ[y, dl], Print["dl survives"]; Abort[]]; y];
classes = <|"Rr11+Fdef (inner Sigma, insertion outer)" -> Rr11 + (cs + cf) Fdef,
   "Rr22 (insertion inside Sigma; Fmis dropped)" -> Rr22,
   "Cc11+Cc22+2cs X1 (crossed, outer leg)" -> Cc11 + Cc22 + 2 cs X1,
   "CcKL (crossed, middle leg)" -> CcKL,
   "VP+PX (Y^2 TrY^2)" -> VP + PX|>;
norm = Exp[eps EulerGamma]/Gamma[1 - eps];
cl[x_] := Collect[x, eps, Factor];
ser0[x_] := Normal[Series[x, {eps, 0, 0}]];
res = <||>;
Do[Module[{g = classes[k], c0, c1, exact, literal},
   c0 = lim[g /. {cc[0] -> 1, cc[1] -> 0}]; c1 = lim[g /. {cc[0] -> 0, cc[1] -> 1}];
   exact = ser0[norm (-c0 - c1/2)/16]; literal = ser0[norm (-c0 - c1)/16];
   res[k] = {exact, literal};
   Print[k, ":\n   c0/16 = ", cl[ser0[c0/16]], "\n   c1/16 = ", cl[ser0[c1/16]],
    "\n   rule  x = ", cl[exact], "\n   literal x = ", cl[literal]]], {k, Keys[classes]}];

x4 = cl[Simplify[Total[Map[res[#][[1]] &, Take[Keys[classes], 4]]]]];
x2 = cl[Simplify[res["VP+PX (Y^2 TrY^2)"][[1]]]];
x4lit = cl[Simplify[Total[Map[res[#][[2]] &, Take[Keys[classes], 4]]]]];
x2lit = cl[Simplify[res["VP+PX (Y^2 TrY^2)"][[2]]]];
t4 = -xi (17 + 3 xi)/(24 eps) - (3 xi^2 + 519 xi + 4558)/1440;
t2 = (153 + 4 xi + 3 xi^2)/(720 eps) + (471 xi^2 - 92 xi + 1221)/43200;
Print["================ result ================"];
Print["Y^4      rule:    x = ", x4, "\n   target - rule = ", Simplify[t4 - x4]];
Print["Y^2TrY^2 rule:    x = ", x2, "\n   target - rule = ", Simplify[t2 - x2]];
Print["Y^4      literal: x = ", x4lit, "   target - literal = ", cl[Simplify[t4 - x4lit]]];
Print["Y^2TrY^2 literal: x = ", x2lit, "   target - literal = ", cl[Simplify[t2 - x2lit]]];
Print["one-loop check (mode lemma, j=0): x1 = ", Simplify[ser0[norm (-lim[X1 /. cc[0] -> 1])/16]], "   [expected (5+xi)/6]"];
