(* Track J4, step 3: photon two-point function.
   (a) Defect identity for p_mu on the closed loop: in the chiral model, with 4D numerators,
         qbar-slash p-slash (q+p)bar-slash / (q^2 (q+p)^2) = S(q) - S(q+p) + qhat^2 pslash/(q^2 (q+p)^2),
       so p_mu p_nu Pi^{mu nu} = sum of diagrams with the mu vertex and its two neighbouring numerators
       replaced by pslash times qhat^2 (telescoping terms vanish by shifts).  With kinetic counterterm c
       (h5 sign conventions: vertex +c, kinetic -c qbar^2/q^2) the one-loop counterterm defects are
         sct:  c h pslash/(AB) (-1 + h/A + h/B),   fct (no vertex):  -c h pslash/(AB) (3 - h/A - h/B).
       Check (massless engine, p != 0): Q_defect = Q of h5  ->  N = Q/p^4 = (17+5 xi)/48.
   (b) Nested mode rule: outer loop = k (insertion qhat^2 = khat^2 on the lines next to mu), inner loop l
       in d dimensions; hard region = Taylor expansion in p at fixed mode mass, to O(p^4); one leading
       soft region (diagram V, l ~ p), which factorises into a 4D one-loop heavy-mode constant times a
       one-loop d-dim bubble at p.  Lemma weights 1/(1+j).  Target N = (17+5xi)/48. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "trackH", "h_engine.wl"}]];
pv = {P, 0, 0, 0}; gx = 1 - xi;
comp[K] = kv; comp[L] = lv; comp[Pv] = pv; comp[KP] = kv + pv; comp[LP] = lv + pv; comp[mL] = -lv; comp[KL] = kv - lv; comp[LK] = lv - kv;
s = idx[2]; un5[j_] := UnitVector[5, j];
phx[terms_, ss_, kk_, uv_] := Flatten[Table[{t, {gx t[[1]], t[[2]] /. ss -> kk, t[[3]] + uv}}, {t, terms}], 1];
toC[expr_] := expr /. pr[a_, b_] :> mdot[comp[a], comp[b]];
cs = -xi/eps; cf = (5 + xi)/6; fac = 1/2;
pfQ[list_] := fac toC[contract[trG[list /. {mu -> Pv, nu -> Pv}], 4]];
defect[list_] := Module[{pos = Position[list, mu][[1, 1]], n = Length[list], lft, rgt},
   lft = Mod[pos - 2, n] + 1; rgt = Mod[pos, n] + 1;
   Delete[ReplacePart[list, pos -> Pv], {{lft}, {rgt}}]];
Vt = phx[{{1, {mu, KP, s, LP, nu, L, s, K}, {1, 1, 1, 1, 1}}}, s, KL, un5[5]];
Sat = phx[{{1, {mu, K, s, L, s, K, nu, KP}, {2, 1, 1, 0, 1}}}, s, KL, un5[5]];
Sbt = phx[{{1, {mu, K, nu, KP, s, LP, s, KP}, {1, 2, 0, 1, 1}}}, s, KL, un5[5]];
dterms[tl_] := Map[{#[[1]], defect[#[[2]]], #[[3]]} &, tl];
(* one-loop counterterm defects, as {coefficient, numerator factor, indices} for -wick1[pfQ[{Pv,nu}] ...] *)
ct1 = {{-cs - 3 cf, h11, {1, 1}}, {-cs - cf, h11^2, {2, 1}}, {-cs - cf, h11^2, {1, 2}}};
e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
cl[x_] := Collect[x, {eps, Lp}, Factor];
target = (17 + 5 xi)/48;

If[MemberQ[$ScriptCommandLine, "check"],
 Print["=== (a) defect identity, massless engine, p != 0 ==="];
 Q2 = Sum[t[[1]] wick2[pfQ[t[[2]]] h11, t[[3]]], {t, dterms[Join[Vt, Sat, Sbt]]}];
 Q1 = -Sum[c[[1]] wick1[pfQ[{Pv, nu}] c[[2]], c[[3]]], {c, ct1}];
 Qd = Simplify[e2[Q2] + e1[Q1]];
 Print["Q_defect/p^4 = ", cl[Qd/P2^2], "    target N = ", target, "   difference ", Simplify[Qd/P2^2 - target]];
 Print["   of which two-loop defect diagrams: ", cl[Simplify[e2[Q2]/P2^2]], "   one-loop ct defects: ", cl[Simplify[e1[Q1]/P2^2]]];
];

(* ================= (b) nested mode rule ================= *)
ov = {o0, o1, o2, o3};
(* 4D angular average over ov (Minkowski), polynomial in ov components *)
lap4[f_] := Sum[eta[[i]] D[f, ov[[i]], ov[[i]]], {i, 4}];
angAvg[f_] := Module[{e = Expand[f], rules, deg, out = 0, g, n},
   rules = GroupBy[CoefficientRules[e, ov], Total[#[[1]]] &];
   Do[n = deg/2; If[OddQ[deg], Continue[]];
    g = Total[Map[#[[2]] Times @@ (ov^#[[1]]) &, rules[deg]]];
    out += OO^n Nest[lap4, g, n]/(2^n n! Product[4 + 2 i, {i, 0, n - 1}]), {deg, Keys[rules]}];
   Expand[out]];  (* OO = obar^2 (Minkowski) *)
outerI[m_, c_] := Gamma[m + 2 - dl] Gamma[c - m - 2 + dl]/(Gamma[2 - dl] Gamma[c]);
outerInt[expr_] := Module[{e, terms},
   e = Expand[expr /. OO -> -QQ];
   If[e === 0, Return[0]];
   terms = If[Head[e] === Plus, List @@ e, {e}];
   Total[Map[Function[tm, Module[{m = Exponent[tm, QQ], c = -Exponent[tm, MP], j = Exponent[tm, jj], co},
       co = tm/(QQ^m MP^(-c) jj^j);
       If[! FreeQ[co, QQ | MP | jj | o0 | o1 | o2 | o3 | k0 | k1 | k2 | k3 | l0 | l1 | l2 | l3], Print["bad term ", tm]; Abort[]];
       co cc[j] outerI[m, c + j eps]]], terms]]];
(* generalised one-loop Schwinger routine: loop kv, lines kv (a1) and kv+pe (a2), pe a symbolic 4-vector;
   returns polynomial in components of pe and mp2 = -(pe)^2 (full d-dim), mp2^(-eps) and e^(eps gE) stripped *)
wick1g[num_, a_List, pe_List] := Module[{O, cur, tot, j, poly, rules, u, x, xs},
   xs = {x[1], x[2]};
   O[f_] := Expand[-(u/4) (lapBar[f, kv, kv])];
   cur = Expand[num]; tot = cur; j = 1;
   While[cur =!= 0, cur = O[cur]/j; tot += cur; j++];
   poly = Expand[tot /. Thread[kv -> -u x[2] pe]];
   If[poly === 0, Return[0]];
   rules = CoefficientRules[poly, Join[{u}, xs]];
   Sum[Module[{m = rl[[1, 1]], n = rl[[1, 2 ;; 3]], aa},
     aa = a + n;
     rl[[2]] Pochhammer[a[[1]], n[[1]]] Pochhammer[a[[2]], n[[2]]] ser[g1[4 + 2 m - 2 eps, aa[[1]], aa[[2]]]] mp2^(2 + m - Total[aa])], {rl, rules}]];
b0 = Gamma[1 + eps] Gamma[1 - eps]^2/Gamma[1 - 2 eps];
(* hard region of a two-loop defect term: Taylor in p (P -> t P) to t^4 *)
hard[num_, a_List] := Module[{n1, ser4, terms, res = 0},
   (* integrand = num * Dk^-a1 Dkp^-a2 Dl^-a3 Dlp^-a4 Dkl^-a5 ; Dkp = Dk - 2 tt k0 P - tt^2 P^2, Dlp likewise *)
   n1 = Expand[(num /. P -> tt P) (-1) ];   (* insertion h11 = khat^2 = -mu^2 = -1 *)
   ser4 = Normal[Series[n1 (Dk - 2 tt k0 P - tt^2 P^2)^(-a[[2]]) (Dl - 2 tt l0 P - tt^2 P^2)^(-a[[4]]), {tt, 0, 4}]];
   ser4 = Expand[Coefficient[ser4, tt, 4] Dk^(-a[[1]]) Dl^(-a[[3]]) Dkl^(-a[[5]])];
   terms = If[Head[ser4] === Plus, List @@ ser4, {ser4}];
   (* group by (Dk, Dl, Dkl) powers *)
   terms = GroupBy[terms, {Exponent[#, Dk], Exponent[#, Dl], Exponent[#, Dkl]} &];
   Do[Module[{ek = key[[1]], el = key[[2]], ekl = key[[3]], nn, w},
      nn = Total[terms[key]]/(Dk^ek Dl^el Dkl^ekl);
      (* inner loop l, lines l (-el) and l - k (-ekl): rename l -> loop kv, outer k -> ov ; pe = -ov *)
      nn = Expand[nn /. Thread[kv -> ov] /. Thread[lv -> kv]];
      w = wick1g[nn, {-el, -ekl}, -ov];
      If[w =!= 0,
       res += outerInt[angAvg[Expand[w /. mp2 -> MP]] /. {} // (# /. OO -> OO &) // (Expand[# MP^(ek) jj Exp[eps EulerGamma] /. B0 -> b0] &)]]],
    {key, Keys[terms]}];
   res];
(* soft region of V: l ~ p, hard lines K, KP, KL at l = p = 0 (KL numerators -> k) ; outer 4D, inner exact at p *)
compS[x_] := If[x === KL, kv, comp[x]];
toCs[expr_] := expr /. pr[a_, b_] :> mdot[compS[a], compS[b]];
pfQs[list_] := fac toCs[contract[trG[list /. {mu -> Pv, nu -> Pv}], 4]];
softV[list_, a_List] := Module[{nn, w},
   nn = Expand[pfQs[list] (-1)];   (* insertion -mu^2 *)
   nn = Expand[nn /. Thread[kv -> ov] /. Thread[lv -> kv]];   (* soft loop l -> kv, hard k -> ov *)
   w = wick1[nn, {a[[3]], a[[4]]}];   (* lines l, l+p with p = (P,0,0,0); returns P, mp2 = -p^2 *)
   If[w === 0, 0,
    outerInt[Expand[angAvg[Expand[w /. mp2 -> -P^2]] MP^(-(a[[1]] + a[[2]] + a[[5]])) Exp[eps EulerGamma] /. B0 -> b0]]]];
(* one-loop counterterm defects at fixed mode: Taylor in p to t^4 *)
oneCT[c_, nf_, a_List] := Module[{n1, ser4},
   n1 = Expand[(-1) c pfQ[{Pv, nu}] (nf /. h11 -> -1) /. P -> tt P];
   ser4 = Normal[Series[n1 Dk^(-a[[1]]) (Dk - 2 tt k0 P - tt^2 P^2)^(-a[[2]]), {tt, 0, 4}]];
   ser4 = Expand[Coefficient[ser4, tt, 4] /. Thread[kv -> ov] /. Dk -> MP];
   outerInt[angAvg[ser4]]];

lim[x_] := Simplify[Normal[Series[x, {dl, 0, 0}]]];
norm = Exp[eps EulerGamma]/Gamma[1 - eps];
ser0[x_] := Normal[Series[x, {eps, 0, 0}]];
cj[g_] := {lim[g /. {cc[0] -> 1, cc[1] -> 0}], lim[g /. {cc[0] -> 0, cc[1] -> 1}]};
Print["=== (b) nested mode rule, photon ==="];
hV = Sum[t[[1]] hard[pfQ[t[[2]]], t[[3]]], {t, dterms[Vt]}];
hSa = Sum[t[[1]] hard[pfQ[t[[2]]], t[[3]]], {t, dterms[Sat]}];
hSb = Sum[t[[1]] hard[pfQ[t[[2]]], t[[3]]], {t, dterms[Sbt]}];
sV = Sum[t[[1]] softV[t[[2]], t[[3]]], {t, dterms[Vt]}];
cts = Sum[oneCT[c[[1]], c[[2]], c[[3]]], {c, ct1}];
pieces = <|"V hard" -> hV, "Sa+Sb hard" -> hSa + hSb, "V soft (l~p)" -> sV, "one-loop ct defects" -> cts|>;
tot = {0, 0};
Do[Module[{c = cj[pieces[k]]},
   Print[k, ":  c0/p^4 = ", cl[ser0[c[[1]]/P^4]], "   c1/p^4 = ", cl[ser0[c[[2]]/P^4]]];
   tot += c], {k, Keys[pieces]}];
(* soft region carries (-p^2)^(-eps): set Lp = 0 (local check: must be eps^0 finite and L free) *)
Nrule = cl[ser0[norm (-tot[[1]] - tot[[2]]/2)/P^4]];
Nlit = cl[ser0[norm (-tot[[1]] - tot[[2]])/P^4]];
Print["rule:    N = ", Nrule, "    target ", target, "   difference ", Simplify[Nrule - target]];
Print["literal: N = ", Nlit, "   difference ", Simplify[Nlit - target]];
