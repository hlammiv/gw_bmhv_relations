(* COPY of calc/refH/ref_engine.wl (referee engine of Track H), unmodified below this line; copied for Track M so that the original is not touched. *)
(* Referee engine for Track H (written from scratch; does not use calc/trackH/h_engine.wl).
   Method (momentum space, no Schwinger parameters, no Tarasov shifts):
   1. BMHV numerators: explicit 4x4 Dirac matrices, evaluated in the frame
        p=(P,0,0,0), k=(k0,ka,0,0), l=(l0,l1,l2,0)   (phat=0),
      rewritten in the O(3) invariants a=kvec^2, b=kvec.lvec, c=lvec^2 and k.p, l.p.
   2. The 3 barred spatial directions are a rank-3 subspace of the N=d-1 directions transverse to p.
      Loop integrals depend on the transverse parts only through A=kT^2, B=kT.lT, C=lT^2 (Euclidean),
      so monomials a^i b^j c^k are replaced by their O(N) averages (computed by solving the
      pairing/"Weingarten" linear system for a rank-3 projector).  khat^2 = a - A exactly.
   3. All numerators become polynomials in k^2,l^2,k.l,k.p,l.p -> inverse propagators
        D1=-k^2, D2=-(k+p)^2, D3=-l^2, D4=-(l+p)^2, D5=-(k-l)^2,
      i.e. scalar integrals F(a1..a5) with integer indices of either sign in d=4-2eps.
   4. F: all a_i>0 -> triangle rule; a non-positive index -> closed form from the
      Chetyrkin-Kataev-Tkachov one-loop formula with polynomial numerator (nested one-loop integrals).
   Normalisation: measure Exp[eps EulerGamma] d^dk/(i Pi^(d/2)) per loop, -p^2 = 1 (logs restored at the end). *)
d = 4 - 2 eps; ORD = 3;
nonpos[x_] := IntegerQ[x] && x <= 0;
(* Gamma[n + c eps] = Gamma[1 + c eps] * rational(eps);  GG[c] stands for Gamma[1 + c eps] *)
gam[x_] := Module[{e = Expand[x], n, c},
   n = e /. eps -> 0; c = Coefficient[e, eps];
   If[! IntegerQ[n], Print["non-integer Gamma argument ", x]; Abort[]];
   If[c === 0, If[n <= 0, Print["Gamma pole ", x]; Abort[]]; Return[Gamma[n]]];
   GG[c] If[n >= 1, Product[j + c eps, {j, 1, n - 1}], 1/Product[j + c eps, {j, n, 0}]]];
G1[a_, b_] := If[nonpos[a] || nonpos[b], 0, gam[d/2 - a] gam[d/2 - b] gam[a + b - d/2]/(gam[a] gam[b] gam[d - a - b])];
(* CKT:  Int P_n(k)/((-k^2)^a (-(k-q)^2)^b) = (-q^2)^(d/2-a-b) Sum_s Gn[n,s,a,b] (q^2)^s {(Box/4)^s/s! P_n}_{k=q} *)
Gn[n_, s_, a_, b_] := If[nonpos[a] || nonpos[b], 0, gam[a + b - s - d/2] gam[d/2 - a + n - s] gam[d/2 - b + s]/(gam[a] gam[b] gam[d - a - b + n])];
cc[n_, s_] := n!/((n - 2 s)! s! 4^s);
(* log Gamma(1+x) = -gamma x + Sum_{k>=2} (-1)^k Zeta(k) x^k/k ;  series of GG[c]^m *)
ClearAll[gser];
gser[c_, m_] := gser[c, m] = Series[Exp[m (-EulerGamma c eps + Sum[(-1)^k Zeta[k] (c eps)^k/k, {k, 2, ORD + 6}])], {eps, 0, ORD + 4}];
e0[nl_] := e0[nl] = Series[Exp[nl eps EulerGamma], {eps, 0, ORD + 4}];
expG[x_, nl_] := Module[{y = Expand[x]},
   If[y === 0, Return[0]];
   y = If[Head[y] === Plus, List @@ y, {y}];
   Total[Function[t, Module[{fs = If[Head[t] === Times, List @@ t, {t}], rat = 1, sr = 1},
        Do[Which[MatchQ[f, GG[_]], sr = sr gser[f[[1]], 1], MatchQ[f, Power[GG[_], _Integer]], sr = sr gser[f[[1, 1]], f[[2]]], True, rat = rat f], {f, fs}];
        If[! FreeQ[rat, GG], Print["GG left in rational part"]; Abort[]];
        Series[Together[rat], {eps, 0, ORD + 4}] sr]] /@ y] e0[nl]];
ser2[x_] := expG[x, 2]; ser1[x_] := expG[x, 1];

ClearAll[F];
F[a1_, a2_, a3_, a4_, a5_] := F[a1, a2, a3, a4, a5] = Which[
   a5 <= 0, If[Min[a1, a2, a3, a4] <= 0, 0, Fa5[a1, a2, a3, a4, -a5]],
   a1 <= 0, Fa1[-a1, a2, a3, a4, a5],
   a2 <= 0, F[a2, a1, a4, a3, a5],
   a3 <= 0, F[a3, a4, a1, a2, a5],
   a4 <= 0, F[a4, a3, a2, a1, a5],
   True, ((a1 (F[a1 + 1, a2, a3, a4, a5 - 1] - F[a1 + 1, a2, a3 - 1, a4, a5]) +
       a2 (F[a1, a2 + 1, a3, a4, a5 - 1] - F[a1, a2 + 1, a3, a4 - 1, a5]))/(d - a1 - a2 - 2 a5))];

(* a5 = -m: D5^m = (D1 + D3 + 2 k.l)^m ; pp = -1 *)
Fa5[a1_, a2_, a3_, a4_, m_] := Module[{tot = 0, X3, X4, poly, r},
   Do[r = m - i - j;
    If[a1 - i > 0,
     Do[
      (* k-integral with q=-p: Gn (pp ll)^s cc (-(l.p))^(r-2s), pp ll = D3, -l.p = -(D3-D4+1)/2 *)
      poly = Expand[Multinomial[i, j, r] 2^r cc[r, s] X3^(j + s) (-(X3 - X4 + 1)/2)^(r - 2 s)];
      tot += Gn[r, s, a1 - i, a2] Total[(#[[2]] G1[a3 - #[[1, 1]], a4 - #[[1, 2]]]) & /@ CoefficientRules[poly, {X3, X4}]],
      {s, 0, Floor[r/2]}]],
    {i, 0, m}, {j, 0, m - i}];
   ser2[tot]];

(* a1 = -m <= 0, a5>0: shift k=k'-p; D1^m = (D2 + 2 k'.p + 1)^m ; q=l+p, q^2=-D4, q.p=(D3-D4-1)/2, (q^2 pp)^s = D4^s *)
Fa1[m_, a2_, a3_, a4_, a5_] := Module[{tot = 0, X3, X4, poly, r, ex},
   If[a2 <= 0, Return[0]];
   Do[r = m - i - j;
    If[a2 - i > 0,
     Do[
      poly = Expand[Multinomial[i, j, r] 2^j cc[j, s] X4^s ((X3 - X4 - 1)/2)^(j - 2 s)];
      ex = d/2 - (a2 - i) - a5;   (* power of D4 from (-q^2)^(d/2-a-b) *)
      tot += Gn[j, s, a2 - i, a5] Total[(#[[2]] G1[a3 - #[[1, 1]], a4 - ex - #[[1, 2]]]) & /@ CoefficientRules[poly, {X3, X4}]],
      {s, 0, Floor[j/2]}]],
    {i, 0, m}, {j, 0, m - i}];
   ser2[tot]];

(* integrand: polynomial in kk,ll,kl,kp,lp (pp=-1 already) over D^a *)
toD = {kk -> -X[1], kp -> (X[1] - X[2] + 1)/2, ll -> -X[3], lp -> (X[3] - X[4] + 1)/2, kl -> (X[5] - X[1] - X[3])/2};
int2[num_, a_List] := Module[{poly = Expand[num /. pp -> -1 /. toD]},
   If[poly === 0, Return[0]];
   Total[(Together[#[[2]]] (F @@ (a - #[[1]]))) & /@ CoefficientRules[poly, Array[X, 5]]]];
ClearAll[I1s];
I1s[a_, b_] := I1s[a, b] = ser1[G1[a, b]];
int1[num_, a_List] := Module[{poly = Expand[num /. pp -> -1 /. toD]},
   If[poly === 0, Return[0]];
   Total[(Together[#[[2]]] I1s @@ (a - #[[1]])) & /@ CoefficientRules[poly, {X[1], X[2]}]]];

(* ---------- O(N) average of a^i b^j c^k for a rank-3 projector in N dims ---------- *)
matchings[{}] := {{}};
matchings[l_List] := Flatten[Table[Prepend[#, {l[[1]], l[[j]]}] & /@ matchings[Delete[l, {{1}, {j}}]], {j, 2, Length[l]}], 1];
nloops[m1_, m2_] := Length[ConnectedComponents[Graph[Union[Flatten[m1]], Join[UndirectedEdge @@@ m1, UndirectedEdge @@@ m2]]]];
ClearAll[wein];
wein[r_] := wein[r] = Module[{ms = matchings[Range[2 r]], p0, M, t},
    p0 = Partition[Range[2 r], 2];
    M = Outer[NN^nloops[#1, #2] &, ms, ms, 1]; t = (3^nloops[p0, #]) & /@ ms;
    {ms, Together[LinearSolve[M, t]]}];
ClearAll[avg];
avg[0, 0, 0] = 1;
avg[i_, j_, k_] := avg[i, j, k] = Module[{vs, ms, cs, dot},
    vs = Flatten[Join[Table[{1, 1}, i], Table[{1, 2}, j], Table[{2, 2}, k]]];
    {ms, cs} = wein[i + j + k];
    dot[1, 1] = AA; dot[1, 2] = dot[2, 1] = BB; dot[2, 2] = CC;
    Collect[Sum[cs[[n]] Product[dot[vs[[pr[[1]]]], vs[[pr[[2]]]]], {pr, ms[[n]]}], {n, Length[ms]}], {AA, BB, CC}, Together]];
toInv = {AA -> -(kk - kp^2/pp), BB -> -(kl - kp lp/pp), CC -> -(ll - lp^2/pp)};

(* ---------- explicit Dirac matrices (chiral/Weyl representation; different from the author's) ---------- *)
eta = {1, -1, -1, -1};
s0 = IdentityMatrix[2]; z2 = ConstantArray[0, {2, 2}];
gm = Join[{ArrayFlatten[{{z2, s0}, {s0, z2}}]}, Table[ArrayFlatten[{{z2, PauliMatrix[i]}, {-PauliMatrix[i], z2}}], {i, 3}]];
g5 = I gm[[1]] . gm[[2]] . gm[[3]] . gm[[4]];
PR = (IdentityMatrix[4] + g5)/2; PL = (IdentityMatrix[4] - g5)/2; id4 = IdentityMatrix[4];
sl[v_] := Sum[eta[[i]] v[[i]] gm[[i]], {i, 4}];
kf = {k0, ka, 0, 0}; lf = {l0, l1, l2, 0}; pf = {P, 0, 0, 0};
(* frame polynomial -> invariants -> O(N) average -> d-dim invariants. AAs = symbol for A (used for khat^2 = ka^2 - AAs) *)
toInvariants[poly_] := Module[{e = Expand[poly], r},
   e = Expand[e /. l2^n_ /; EvenQ[n] :> (cq - l1^2)^(n/2)];
   If[! FreeQ[e, l2], Print["odd power of l2 (not O(3) invariant)"]; Abort[]];
   e = Expand[e /. l1 -> bq/ka];
   e = Expand[e /. ka^n_ /; EvenQ[n] :> aq^(n/2)];
   If[! FreeQ[e, ka], Print["odd power of ka"]; Abort[]];
   e = Expand[e /. {k0 -> kp/P, l0 -> lp/P}];
   e = Expand[e /. P^n_ /; EvenQ[n] :> pp^(n/2)];
   If[! FreeQ[e, P], Print["odd power of P"]; Abort[]];
   e = Together[e]; 
   If[! PolynomialQ[Numerator[e], {aq, bq, cq}] || ! FreeQ[Denominator[e], aq | bq | cq], Print["not polynomial in a,b,c"]; Abort[]];
   r = CoefficientRules[Expand[e], {aq, bq, cq}];
   Total[(#[[2]] avg @@ #[[1]]) & /@ r] /. AAs -> AA /. toInv /. NN -> d - 1];
khat2 = ka^2 - AAs;   (* Minkowski khat^2 (<=0) in the frame *)

(* ---------- symbolic d-dimensional traces for QED/NDR ---------- *)
ClearAll[trD, sp]; SetAttributes[sp, Orderless];
trD[{}] = 4; trD[l_List] := 0 /; OddQ[Length[l]];
trD[l_List] := trD[l] = Expand[Sum[(-1)^j sp[l[[1]], l[[j]]] trD[Delete[l, {{1}, {j}}]], {j, 2, Length[l]}]];
ctr[e_] := FixedPoint[Expand[# //. {sp[ix[i_], ix[i_]] -> d, sp[ix[i_], x_]^2 :> sp[x, x], sp[ix[i_], x_] sp[ix[i_], y_] :> sp[x, y]}] &, Expand[e]];
gram = {{kk, kl, kp}, {kl, ll, lp}, {kp, lp, pp}};
vec[Kq] = {1, 0, 0}; vec[Lq] = {0, 1, 0}; vec[Pq] = {0, 0, 1}; vec[KPq] = {1, 0, 1}; vec[LPq] = {0, 1, 1}; vec[KLq] = {1, -1, 0}; vec[LKq] = {-1, 1, 0}; vec[mLq] = {0, -1, 0};
toG[e_] := Expand[e /. sp[x_, y_] :> vec[x] . gram . vec[y]];
(* output helpers: restore logs.  Lp = log(-p^2) *)
fin2[x_] := Normal[Series[x Exp[-2 eps Lp], {eps, 0, 0}]] /. {Zeta[3] -> z3};
fin1[x_, o_ : 0] := Normal[Series[x Exp[-eps Lp], {eps, 0, o}]] /. {Zeta[3] -> z3};
cl[x_] := Collect[x /. PolyGamma[2, 1] -> -2 z3, {eps, Lp, z3}, Simplify];
