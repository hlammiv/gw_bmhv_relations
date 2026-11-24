(* Two-loop fermion two-point function, Feynman gauge, phat = 0: BMHV chiral QED (with one-loop singular and
   finite counterterm insertions) versus NDR (anticommuting gamma5 = vector-like open line; closed loop = 1/2 Dirac).
   I(p) = i s(p^2) pbarslash P_R.   Units: s^(1) in e^2 Y^2/(16 pi^2); s^(2) in e^4/(256 pi^4), structures Y^4, Y^2 TrY^2.
   Test of item 3: s_B - s_N at two loops must be  z1 * s_N^(1) + local constant  (no other logs, no zeta(3)). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "h_engine.wl"}]];
pv = {P, 0, 0, 0};
comp[K] = kv; comp[L] = lv; comp[Pv] = pv; comp[KP] = kv + pv; comp[LP] = lv + pv; comp[mL] = -lv; comp[KL] = kv - lv; comp[LK] = lv - kv;
hc[K] = {1, 0}; hc[KP] = {1, 0}; hc[L] = {0, 1}; hc[LP] = {0, 1}; hc[mL] = {0, -1}; hc[KL] = {1, -1}; hc[LK] = {-1, 1}; hc[Pv] = {0, 0};
hpair[a_, b_] := hc[a][[1]] hc[b][[1]] h11 + (hc[a][[1]] hc[b][[2]] + hc[a][[2]] hc[b][[1]]) h12 + hc[a][[2]] hc[b][[2]] h22;
r = idx[1]; s = idx[2];

calc[scheme_] := Module[{dim, ddim, toC, pp, k2, q2, N1, I1, IF, IR, IC, IVP, IPs, IPe, IPf, loopfac, out},
   {dim, ddim} = If[scheme === "NDR", {4 - 2 eps, True}, {4, False}];
   toC[expr_] := expr /. pr[a_, b_] :> (mdot[comp[a], comp[b]] + If[ddim, hpair[a, b], 0]);
   pp[list_] := toC[contract[trG[Join[{Pv}, list]], dim]]/(4 P^2);
   k2 = mdot[kv, kv] + If[ddim, h11, 0]; q2 = mdot[kv + pv, kv + pv] + If[ddim, h11, 0];
   N1 = pp[{r, KP, r}];
   I1 = -wick1[N1, {1, 1}];
   (* fermion kinetic CT on the line: factor c * qbar^2/(-q^2) (BMHV) or c * q^2/(-q^2) = -c (NDR) *)
   IF = -wick1[N1 q2, {1, 2}];
   (* photon CT: g^{rho sigma} -> -Pi_ct^{rho sigma}(k), photon index 1 -> 2 *)
   IPs = -wick1[-(-(2/3) (pp[{K, KP, K}] - k2 pp[{r, KP, r}])), {2, 1}];             (* times 1/eps *)
   IPe = If[ddim, 0, -wick1[-((1/3) h11 pp[{r, KP, r}]), {2, 1}]];                     (* times 1/eps, BMHV only *)
   IPf = If[ddim, 0, -wick1[-((1/3) k2 pp[{r, KP, r}]), {2, 1}]];                      (* finite, BMHV only *)
   IR = wick2[pp[{r, KP, s, LP, s, KP, r}], {1, 2, 0, 1, 1}];
   IC = wick2[pp[{s, mL, r, KL, s, KP, r}], {1, 1, 1, 1, 1}];
   IVP = wick2[toC[contract[trG[{Pv, r, KP, s}] (-1/2) trG[{r, L, s, LK}], dim]]/(4 P^2), {2, 1, 1, 0, 1}];
   <|"I1" -> I1, "IF" -> IF, "IPs" -> IPs, "IPe" -> IPe, "IPf" -> IPf, "R" -> IR, "C" -> IC, "VP" -> IVP|>];

e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_, o_ : 0] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, o}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
cl[x_] := Collect[x, {eps, Lp}, Simplify];
cs = -1/eps;
b = calc["BMHV"]; n = calc["NDR"];
Print["one loop: s_B = ", cl[e1[b["I1"]]], "   s_N = ", cl[e1[n["I1"]]]];
s1B = e1[b["I1"]] + cs + 1; s1N = e1[n["I1"]] + cs;
Print["renormalised one loop: s_B^R = ", cl[s1B], "  s_N^R = ", cl[s1N], "   z1 = ", z1 = Simplify[s1B - s1N]];
(* Y^4 *)
B4 = e2[b["R"] + b["C"]] + e1[(cs + 1) b["IF"] + 2 cs b["I1"]];
N4 = e2[n["R"] + n["C"]] + e1[(cs) n["IF"] + 2 cs n["I1"]];
Print["Y^4:  s_B^(2) = ", cl[B4]]; Print["      s_N^(2) = ", cl[N4]];
Print["      s_B - s_N = ", cl[B4 - N4]];
Print["      s_B - s_N - z1*s_N^R(1) = ", cl[B4 - N4 - z1 s1N]];
(* Y^2 Tr Y^2 *)
B2 = e2[b["VP"]] + e1[(b["IPs"] + b["IPe"])/eps + b["IPf"]];
N2 = e2[n["VP"]] + e1[n["IPs"]/eps];
Print["Y^2TrY^2:  s_B^(2) = ", cl[B2]]; Print["           s_N^(2) = ", cl[N2]];
Print["           s_B - s_N = ", cl[B2 - N2]];
Print["paper eq.(2-loop fermion self energy div): BMHV: -(Y^2 TrY^2/(9 eps) + Y^4 (7/(12 eps) + 1/(2 eps^2))) ; QED: -(Y^2 TrY^2/eps + Y^4(3/(4 eps) + 1/(2 eps^2)))  [QED Dirac loop = 2 x NDR chiral loop]"];
