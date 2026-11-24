(* Referee J4d (refJ4d) part 2: group R_o s1 of x[Y^4 TrY^2] (rainbow, outer photon dressed by Pi_R,
   site on the first outer fermion segment; inner one-loop self-energy Sigma on the middle segment):
   disjoint forests {Sigma},{b},{Sigma,b}; three-loop weights j = 0,1,2.  Direct d-dim versus rule.
   Also the two-loop analogue (outer photon bare), group Rr s1 of x[Y^4].  Own derivation, Euclidean.
   Sigma_eff = i qbslash P_R sigma(q),  sigma = e^{eps gE} Gamma(eps) (q^2)^-eps [S0 + S1 qb^2/q^2],
   pole xi/eps; counterterm -K: -xi/eps.  Insertion: S J S (-Sigma_eff) S  ->  qh^2/(q^2)^2 * (-sigma qb^2/q^2). *)

Pb = 2 Exp[EulerGamma ep] Gamma[ep] Gamma[2 - ep]^2/Gamma[4 - 2 ep];
mult[{a1_, b1_}, {a2_, b2_}] := {a1 a2, a1 b2 + b1 a2 + b1 b2 kb2};
KK = kb2 + kh2;
D0 = {1/KK, -(1 - xi)/KK^2};
bub = Pb {2 kb2 + (ep kb2 + kh2)/(1 - ep), -2};
ctt = -(1/(3 ep)) {2 kb2 + kh2, -2} + {-(1/3) kb2, 0};
dress[0] = {{0, D0}};
dress[1] = {{1, -mult[mult[D0, bub], D0]}, {0, -mult[mult[D0, ctt], D0]}};
S0 = 2 Beta[2 - ep, 1 - ep] + (1 - xi) (1/2) (-8 Beta[2 - ep, 1 - ep] + 6 Beta[3 - ep, 1 - ep]);
S1 = (1 - xi) ep Beta[2 - ep, 2 - ep];
sig = {{1, Exp[EulerGamma ep] Gamma[ep] (S0 + S1 qb2/QQ)}, {0, -xi/ep}};   (* {w, coefficient}, times Q^-w ep *)

dd = 4 - 2 ep;
hatfac[a_] := Pochhammer[-ep, a];
np[b_] := IntegerQ[b] && b <= 0;
(* outer loop k; Q = (k+p)^2 power al, K = k^2 power b, numerator (kh2)^a [1 | kb^mu kb^nu] *)
Jx0[a_, al_, b_] := If[np[al] || np[b], 0, With[{E1 = dd/2 + a - al - b},
    Exp[EulerGamma ep] hatfac[a] Gamma[al + b - a - dd/2]/(Gamma[al] Gamma[b]) Beta[al + E1, b + E1] pp^E1]];
Jxg[a_, al_, b_] := If[np[al] || np[b], 0, With[{E2 = dd/2 + a + 1 - al - b},
    Exp[EulerGamma ep] (1/2) hatfac[a] Gamma[al + b - a - 1 - dd/2]/(Gamma[al] Gamma[b]) Beta[al + E2, b + E2] pp^E2]];
Jxp[a_, al_, b_] := If[np[al] || np[b], 0, With[{E1 = dd/2 + a - al - b},
    Exp[EulerGamma ep] hatfac[a] Gamma[al + b - a - dd/2]/(Gamma[al] Gamma[b]) Beta[al + 2 + E1, b + E1] pp^E1]];

terms[e0_] := Module[{e = Expand[e0]}, If[e === 0, {}, If[Head[e] === Plus, List @@ e, {e}]]];

(* integrand pieces: pre(QQ,kh2) * [scalar part, tensor part] of D in (kb2,kh2,KK) *)
directTerm[ws_, pre_, wd_, dterm_] := Module[{al = dterm[[1]], be = dterm[[2]], sx, tb, conv, xr = 0, yr = 0},
  conv[e_] := Expand[Together[e] /. kb2 -> KK2 - kh2 /. qb2 -> QQ - kh2];
  sx = conv[pre (kh2/QQ^2) (-2 al - be kb2) /. KK -> KK2];
  tb = conv[pre (kh2/QQ^2) (2 be) /. KK -> KK2];
  Do[With[{a = Exponent[t, kh2], c = Exponent[t /. kh2 -> 1 /. KK2 -> 1, QQ], d = Exponent[t /. kh2 -> 1 /. QQ -> 1, KK2]},
     xr += (t/(kh2^a QQ^c KK2^d)) Jx0[a, -c + ws ep, -d + wd ep]], {t, terms[sx]}];
  Do[With[{a = Exponent[t, kh2], c = Exponent[t /. kh2 -> 1 /. KK2 -> 1, QQ], d = Exponent[t /. kh2 -> 1 /. QQ -> 1, KK2]},
     xr += (t/(kh2^a QQ^c KK2^d)) Jxg[a, -c + ws ep, -d + wd ep];
     yr += (t/(kh2^a QQ^c KK2^d)) Jxp[a, -c + ws ep, -d + wd ep] pp], {t, terms[tb]}];
  {xr, yr}];

tint[nexp_] := (1/Gamma[2 - dl]) Beta[2 - dl, nexp - 2 + dl] ss^(2 - dl - nexp);
ruleTerm[ws_, pre_, wd_, dterm_] := Module[{al = dterm[[1]], be = dterm[[2]], f, e},
  f = pre (kh2/QQ^2) (-2 al - be kb2 + be kb2/2) /. KK -> QQ;   (* p = 0: k = q *)
  e = Expand[Together[f /. {kh2 -> ss, qb2 -> QQ - ss}] /. kb2 -> QQ - ss];
  Total[Map[With[{j = Exponent[# /. ss -> 1, QQ]}, (#/QQ^j) tint[-j + (ws + wd) ep]] &, terms[e]]]];

ser[x_, o_] := Normal[Series[x, {ep, 0, o}]];

group[nd_] := Module[{dir = {0, 0}, cw, wmax = 1 + nd, xr, sigterms, dts},
  (* pre = -sigma * qb2/Q *)
  Do[Do[dir += directTerm[st[[1]], -st[[2]] qb2/QQ, dt[[1]], dt[[2]]], {dt, dress[nd]}], {st, sig}];
  dir = Simplify /@ {ser[dir[[1]] /. pp -> Exp[LL], 0], ser[dir[[2]] /. pp -> Exp[LL], 0]};
  cw = Table[0, {wmax + 1}];
  Do[Do[cw[[st[[1]] + dt[[1]] + 1]] += ruleTerm[st[[1]], -st[[2]] qb2/QQ, dt[[1]], dt[[2]]], {dt, dress[nd]}], {st, sig}];
  cw = Map[Module[{c = Normal[Series[#, {dl, 0, 0}]]}, If[! FreeQ[c, dl], Print["WARNING dl"]];
      Simplify[ser[c /. ss -> 1, 0]]] &, cw];
  xr = Simplify[ser[Exp[EulerGamma ep]/Gamma[1 - ep] (-Sum[cw[[w + 1]]/(1 + w), {w, 0, wmax}]), 0]];
  Print["===== R s1 group, outer photon dressing order ", nd, " (loops ", 2 + nd, ")"];
  Do[Print["  c_", w, " = ", Collect[cw[[w + 1]], ep, Factor]], {w, 0, wmax}];
  Print["  direct x = ", Collect[dir[[1]], {ep, LL}, Factor]];
  Print["  direct y = ", Collect[dir[[2]], {ep, LL}, Factor]];
  Print["  rule   x = ", Collect[xr, ep, Factor]];
  Print["  direct - rule (x) = ", Simplify[dir[[1]] - xr]];
  Print["  xi = 1: direct x = ", Expand[dir[[1]] /. xi -> 1], " ; rule x = ", Expand[xr /. xi -> 1]];
  {dir, cw, xr}];

Print["sigma pole check (should be xi/ep): ", Simplify[Coefficient[ser[sig[[1, 2]], 0], ep, -1]]];
g2 = group[0];
g3 = group[1];
Print["  worker R_o s1 at xi = 1: 11/(108 ep^2) + 23/(432 ep) - 2089/15552; difference = ",
  Simplify[(g3[[3]] /. xi -> 1) - (11/(108 ep^2) + 23/(432 ep) - 2089/15552)]];
Print["  worker two-loop Rb s1 (general xi) - mine (rule) = ",
  Simplify[g2[[3]] - (xi (3 xi + 13)/(48 ep) + (69 xi^2 - 3 xi - 226)/2880)]];
Print["  worker R_o s1 (general xi) - mine (rule) = ",
  Simplify[g3[[3]] - (xi (xi^2 + xi + 53)/(540 ep^2) + (1789 xi^3 + 254 xi^2 + 13312 xi - 3280)/(226800 ep) -
      (89899 xi^3 + 616664 xi^2 + 10574642 xi + 1513920)/95256000)]];
Print["  leading poles c_j eps^-2: ", Table[Coefficient[g3[[2, w + 1]], ep, -2], {w, 0, 2}]];
