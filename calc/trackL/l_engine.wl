(* Track H two-loop engine.  Massless two-loop propagator integrals with arbitrary polynomial
   numerators in 4-dim ("barred") loop-momentum components and evanescent invariants.
   Conventions: Minkowski (+,-,-,-), d = 4-2 eps, measure per loop  d^dk/(i Pi^(d/2)) * Exp[eps EulerGamma],
   propagators 1/(-q^2); family q1=k, q2=k+p, q3=l, q4=l+p, q5=k-l.
   External p: barred part pb = (P,0,0,0); p^2 = P^2 + ph2 (ph2 = phat^2, kept symbolic; ph2=0 allowed).
   Numerators: polynomials in kc[0..3], lc[0..3] (contravariant barred components) and h11,h12,h22
   (= khat^2, khat.lhat, lhat^2; only allowed when ph2 = 0, since no shift is applied to them).
   Method: Schwinger parametrisation; Wick contractions <k_i^mu k_j^nu> = -(1/2)(A^-1)_ij g^{mu nu};
   every factor 1/U shifts d -> d+2 and every x_i raises a_i (Tarasov); scalar integrals with
   integer indices in shifted dimension by the triangle rule down to products of one-loop G functions. *)

ClearAll[g1, Fval, F2, wick2, wick1, eps];
eta = {1, -1, -1, -1};
kc[i_] := ToExpression["k" <> ToString[i]]; lc[i_] := ToExpression["l" <> ToString[i]];
kv = Array[kc[# - 1] &, 4]; lv = Array[lc[# - 1] &, 4];
mdot[a_, b_] := a . (eta b);

(* one-loop G function in D dimensions, D exact expression in eps.
   Fast expansion: Gamma[n + c eps] = Gamma[1 + c eps] * rational(eps) for integer n. *)
gam[x_] := Module[{n = x /. eps -> 0, c = Coefficient[x, eps], e},
   If[! IntegerQ[n], Print["non-integer Gamma argument ", x]; Abort[]];
   If[c === 0, If[n <= 0, Print["Gamma pole ", x]; Abort[]]; Return[Gamma[n]]];
   e = c eps;
   GG[c] If[n >= 1, Product[j + e, {j, 1, n - 1}], 1/Product[j + e, {j, n, 0}]]];
g1[D_, a_, b_] := 0 /; (IntegerQ[a] && a <= 0) || (IntegerQ[b] && b <= 0);
g1[D_, a_, b_] := gam[a + b - D/2] gam[D/2 - a] gam[D/2 - b]/(gam[a] gam[b] gam[D - a - b]);
(* Every terminal integral is a rational function of eps times one of three Gamma-function bases:
     B0 = Gamma[1+eps] Gamma[1-eps]^2/Gamma[1-2 eps]            (one-loop bubble)
     B1 = B0^2                                                   (product of two bubbles)
     B2 = Gamma[1+2 eps] Gamma[1-eps]^3/Gamma[1-3 eps]           (nested bubbles)
   so the whole reduction is exact rational arithmetic in eps. *)
gg0 = GG[1] GG[-1]^2/GG[-2]; gg1 = gg0^2; gg2 = GG[2] GG[-1]^3/GG[-3];
ser[x_] := Module[{y, gg},
   If[x === 0, Return[0]];
   y = Together[x /. GG[_] -> 1];
   gg = Cancel[x/(x /. GG[_] -> 1)];
   Which[gg === gg0, y B0, gg === gg1, y B1, gg === gg2, y B2, True, Print["unknown Gamma structure ", gg]; Abort[]]];
col[x_] := Collect[x, {B0, B1, B2}, Together];
Bser = {B0 -> Series[Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps], {eps, 0, 8}],
   B1 -> Series[(Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps])^2, {eps, 0, 8}],
   B2 -> Series[Gamma[1 + 2 eps] Gamma[1 - eps]^3/Gamma[1 - 3 eps], {eps, 0, 8}]};

(* Fval[m,{a1..a5}]: two-loop scalar integral in D=4+2m-2eps, without the factor (-p^2)^(D - Sum a) and
   without Exp[2 eps EulerGamma] *)
Fval[m_, a : {a1_, a2_, a3_, a4_, a5_}] := Fval[m, a] = Module[{D = 4 + 2 m - 2 eps},
   Which[
    Min[a] < 0, Print["negative index ", a]; Abort[],
    a5 == 0, ser[g1[D, a1, a2] g1[D, a3, a4]],
    a1 == 0, ser[g1[D, a2, a5] g1[D, a3, a4 + a2 + a5 - D/2]],
    a2 == 0, ser[g1[D, a1, a5] g1[D, a3 + a1 + a5 - D/2, a4]],
    a3 == 0, ser[g1[D, a4, a5] g1[D, a1, a2 + a4 + a5 - D/2]],
    a4 == 0, ser[g1[D, a3, a5] g1[D, a1 + a3 + a5 - D/2, a2]],
    True, col[(a1 (Fval[m, {a1 + 1, a2, a3, a4, a5 - 1}] - Fval[m, {a1 + 1, a2, a3 - 1, a4, a5}])
        + a2 (Fval[m, {a1, a2 + 1, a3, a4, a5 - 1}] - Fval[m, {a1, a2 + 1, a3, a4 - 1, a5}]))/(D - a1 - a2 - 2 a5)]]];

(* ---- Wick contraction operators ---- *)
lapBar[f_, v_, w_] := Sum[eta[[i]] D[f, v[[i]], w[[i]]], {i, 4}];
(* evanescent sector, n = -2 eps, functions of h11,h12,h22 *)
nh = -2 eps;
lapH11[f_] := 2 nh D[f, h11] + 4 h11 D[f, {h11, 2}] + 4 h12 D[f, h11, h12] + h22 D[f, {h12, 2}];
lapH22[f_] := 2 nh D[f, h22] + 4 h22 D[f, {h22, 2}] + 4 h12 D[f, h22, h12] + h11 D[f, {h12, 2}];
lapH12[f_] := nh D[f, h12] + 2 h11 D[f, h11, h12] + 4 h12 D[f, h11, h22] + h12 D[f, {h12, 2}] + 2 h22 D[f, h12, h22];

(* two-loop: num polynomial; a = base indices; returns coefficient series in eps (SeriesData), as a
   polynomial in P and mp2^(integer) with overall (-p^2)^(-2 eps) Exp[2 eps EulerGamma] stripped.
   mp2 stands for -p^2 (full d-dim p^2). *)
wick2[num_, a_List] := Module[{xs, on, adj, b, O, cur, tot, j, mean, poly, rules, res, u, x},
   xs = Array[x, 5]; on = Table[If[a[[i]] > 0, x[i], 0], {i, 5}];
   adj = {{on[[3]] + on[[4]] + on[[5]], on[[5]]}, {on[[5]], on[[1]] + on[[2]] + on[[5]]}};
   b = {on[[2]], on[[4]]};
   O[f_] := Expand[-(u/4) (adj[[1, 1]] (lapBar[f, kv, kv] + lapH11[f]) + 2 adj[[1, 2]] (lapBar[f, kv, lv] + lapH12[f])
        + adj[[2, 2]] (lapBar[f, lv, lv] + lapH22[f]))];
   cur = Expand[num]; tot = cur; j = 1;
   While[cur =!= 0, cur = O[cur]/j; tot += cur; j++];
   mean = -u (adj . b);
   poly = Expand[tot /. {h11 -> 0, h12 -> 0, h22 -> 0} /. Thread[kv -> mean[[1]] {P, 0, 0, 0}] /. Thread[lv -> mean[[2]] {P, 0, 0, 0}]];
   If[poly === 0, Return[0]];
   rules = CoefficientRules[poly, Join[{u}, xs]];
   res = Sum[Module[{m = r[[1, 1]], n = r[[1, 2 ;; 6]], aa},
      aa = a + n;
      r[[2]] Product[Pochhammer[a[[i]], n[[i]]], {i, 5}] Fval[m, aa] mp2^(4 + 2 m - Total[aa])], {r, rules}];
   Collect[res, {B0, B1, B2, mp2, P}, Together]];

(* one-loop: lines k (a1), k+p (a2); numerator in kv and h11 *)
wick1[num_, a_List] := Module[{O, cur, tot, j, poly, rules, u, x, xs},
   xs = {x[1], x[2]};
   O[f_] := Expand[-(u/4) (lapBar[f, kv, kv] + 2 nh D[f, h11] + 4 h11 D[f, {h11, 2}])];
   cur = Expand[num]; tot = cur; j = 1;
   While[cur =!= 0, cur = O[cur]/j; tot += cur; j++];
   poly = Expand[tot /. h11 -> 0 /. Thread[kv -> -u x[2] {P, 0, 0, 0}]];
   If[poly === 0, Return[0]];
   rules = CoefficientRules[poly, Join[{u}, xs]];
   Sum[Module[{m = r[[1, 1]], n = r[[1, 2 ;; 3]], aa},
     aa = a + n;
     r[[2]] Pochhammer[a[[1]], n[[1]]] Pochhammer[a[[2]], n[[2]]] ser[g1[4 + 2 m - 2 eps, aa[[1]], aa[[2]]]] mp2^(2 + m - Total[aa])], {r, rules}] // Collect[#, {B0, mp2, P}, Together] &];

(* ---- symbolic Dirac traces (gamma5-even part): tr of a list of symbols, tr 1 = 4 ---- *)
ClearAll[trG, pr];
SetAttributes[pr, Orderless];
trG[{}] = 4;
trG[l_List] := 0 /; OddQ[Length[l]];
trG[l_List] := trG[l] = Expand[Sum[(-1)^j pr[l[[1]], l[[j]]] trG[Delete[l, {{1}, {j}}]], {j, 2, Length[l]}]];
(* contract dummy indices idx[i] in dimension dim *)
contract[expr_, dim_] := FixedPoint[Expand[# //. {pr[idx[i_], idx[i_]] -> dim, pr[idx[i_], a_]^2 :> pr[a, a],
       pr[idx[i_], a_] pr[idx[i_], b_] :> pr[a, b]}] &, Expand[expr]];

(* ================= Track L additions: mixed 4-dim / d-dim tensor algebra =================
   pr4[a,b]: contraction with the 4-dimensional (barred) metric; prD[a,b]: with the d-dimensional metric.
   Arguments: dummy indices idx[i] or vectors (linear combinations of the symbols K, L, Pv).
   A dummy index shared by a pr4 and a prD is a barred index. dd = 4 - 2 eps. *)
ClearAll[pr4, prD, contractM, cvec, toCompM, v3D, v34];
SetAttributes[pr4, Orderless]; SetAttributes[prD, Orderless];
dd = 4 - 2 eps;
contractM[expr_] := FixedPoint[Expand[# //. {pr4[idx[i_], idx[i_]] -> 4, prD[idx[i_], idx[i_]] -> dd,
       pr4[idx[i_], a_]^2 :> pr4[a, a], prD[idx[i_], a_]^2 :> prD[a, a],
       pr4[idx[i_], a_] pr4[idx[i_], b_] :> pr4[a, b], pr4[idx[i_], a_] prD[idx[i_], b_] :> pr4[a, b],
       prD[idx[i_], a_] prD[idx[i_], b_] :> prD[a, b]}] &, Expand[expr]];
pvec = {P, 0, 0, 0};
cvec[v_] := Expand[v /. {K -> kv, L -> lv, Pv -> pvec}];
hcf[v_] := {Coefficient[v, K], Coefficient[v, L]};
hatM[a_, b_] := Module[{x = hcf[a], y = hcf[b]}, x[[1]] y[[1]] h11 + (x[[1]] y[[2]] + x[[2]] y[[1]]) h12 + x[[2]] y[[2]] h22];
toCompM[expr_] := Module[{e = expr},
   If[! FreeQ[e, idx], Print["uncontracted index: ", Cases[e, _idx, Infinity] // Union]; Abort[]];
   Expand[e /. {pr4[a_, b_] :> mdot[cvec[a], cvec[b]], prD[a_, b_] :> mdot[cvec[a], cvec[b]] + hatM[a, b]}]];
(* three-gluon vertex, all momenta incoming, without g f^{abc}:  legs {index, momentum} *)
v3D[{m1_, k1_}, {m2_, k2_}, {m3_, k3_}] := prD[m1, m2] prD[m3, k1 - k2] + prD[m2, m3] prD[m1, k2 - k3] + prD[m3, m1] prD[m2, k3 - k1];
v34[{m1_, k1_}, {m2_, k2_}, {m3_, k3_}] := pr4[m1, m2] pr4[m3, k1 - k2] + pr4[m2, m3] pr4[m1, k2 - k3] + pr4[m3, m1] pr4[m2, k3 - k1];
(* fermion trace (gamma5-even part, factor 1/2 for the chiral projector NOT included) with metric type *)
trM[list_, type_] := trG[list] /. pr -> type;
pr4[0, _] := 0; prD[0, _] := 0;
