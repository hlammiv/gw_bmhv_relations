(* Referee, Track M.  INTEGRAL FORMULAE ONLY.
   Lines below are the scalar-integral block of calc/refH/ref_engine.wl (= calc/trackM/m_engine.wl lines 17-86, 139-141):
   one-loop G function, CKT one-loop formula with numerator, triangle rule for the massless two-loop propagator family
     D1=-k^2, D2=-(k+p)^2, D3=-l^2, D4=-(l+p)^2, D5=-(k-l)^2,  measure Exp[eps EulerGamma] d^dk/(i Pi^(d/2)), -p^2=1.
   The task permits reuse of standard two-loop massless integral formulae AFTER checking them: the checks are in
   rm0_intcheck.wl (IBP identities not used in the construction, known values).  NOTHING of the author's gamma algebra,
   O(N) averaging, diagram generator, projection or counterterm bookkeeping is used anywhere in calc/refM. *)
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
fin2[x_] := Normal[Series[x Exp[-2 eps Lp], {eps, 0, 0}]] /. {Zeta[3] -> z3};
fin1[x_, o_ : 0] := Normal[Series[x Exp[-eps Lp], {eps, 0, o}]] /. {Zeta[3] -> z3};
cl[x_] := Collect[x /. PolyGamma[2, 1] -> -2 z3, {eps, Lp, z3}, Simplify];
