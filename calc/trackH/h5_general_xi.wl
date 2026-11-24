(* General gauge parameter xi: two-loop two-point sector, BMHV chiral QED versus NDR.
   Photon propagator -i [g - (1-xi) k k/k^2]/k^2.  One-loop counterterms: c_s = -xi/eps (kinetic and vertex),
   c_f = (5+xi)/6 (kinetic only, four-dimensional form), photon counterterms xi-independent.
   Targets: 2312.11291 Eq.(Sfct_2-Loop), Eq.(Ssct_2-Loop), Eq.(2-Loop-STIBreaking).  phat = 0. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "h_engine.wl"}]];
pv = {P, 0, 0, 0}; gx = 1 - xi;
comp[K] = kv; comp[L] = lv; comp[Pv] = pv; comp[KP] = kv + pv; comp[LP] = lv + pv; comp[mL] = -lv; comp[KL] = kv - lv; comp[LK] = lv - kv;
hc[K] = {1, 0}; hc[KP] = {1, 0}; hc[L] = {0, 1}; hc[LP] = {0, 1}; hc[mL] = {0, -1}; hc[KL] = {1, -1}; hc[LK] = {-1, 1}; hc[Pv] = {0, 0};
hpair[a_, b_] := hc[a][[1]] hc[b][[1]] h11 + (hc[a][[1]] hc[b][[2]] + hc[a][[2]] hc[b][[1]]) h12 + hc[a][[2]] hc[b][[2]] h22;
r = idx[1]; s = idx[2]; hKL = h11 - 2 h12 + h22;
un5[j_] := UnitVector[5, j]; un2[j_] := UnitVector[2, j];
(* term = {coef, list, index vector}; photon with index symbol ss, momentum symbol kk, on line j *)
phx[terms_, ss_, kk_, uv_] := Flatten[Table[{t, {gx t[[1]], t[[2]] /. ss -> kk, t[[3]] + uv}}, {t, terms}], 1];
setScheme[scheme_] := ({dim, ddim} = If[scheme === "NDR", {4 - 2 eps, True}, {4, False}];
   toC[expr_] := expr /. pr[a_, b_] :> (mdot[comp[a], comp[b]] + If[ddim, hpair[a, b], 0]);
   ksq = mdot[kv, kv] + If[ddim, h11, 0]; qsq = mdot[kv + pv, kv + pv] + If[ddim, h11, 0];);
tr2[pf_, terms_, extra_ : 1] := Sum[t[[1]] wick2[pf[t[[2]]] extra, t[[3]]], {t, terms}];
tr1[pf_, terms_, extra_ : 1] := Sum[t[[1]] wick1[pf[t[[2]]] extra, t[[3]]], {t, terms}];
e2[x_] := Normal[Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
e1[x_, o_ : 0] := Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, o}]] /. mp2 -> -P2 /. P -> Sqrt[P2];
cl[x_] := Collect[x, {eps, Lp}, Factor];
cs = -xi/eps; cf = (5 + xi)/6;
(* photon counterterm sandwiched between two propagators: tensor  Ab g + Bb kk  ->  list of {coef, "g" or "kk", shift of photon index} *)
photonCT[] := Module[{Aev, B, A},
   (* Pi_ct = A gbar + B kbar kbar; returns terms for -D.Pi.D with coefficient functions of loop momentum *)
   A = If[ddim, (2/(3 eps)) ksq, (2/(3 eps)) mdot[kv, kv] + h11/(3 eps) + mdot[kv, kv]/3]; B = -2/(3 eps);
   kb2x = If[ddim, ksq, mdot[kv, kv]];
   {{-A, "g", 0}, {-B, "kk", 0}, {-2 gx (A + B kb2x), "kk", 1}, {-gx^2 (A kb2x + B kb2x^2), "kk", 2}}];

(* ================= photon self-energy ================= *)
photon[scheme_] := Module[{fac, res = <||>, pf, V, Sa, Sb, one, onek, onekp},
   setScheme[scheme]; fac = If[scheme === "NDR", 1, 1/2];   (* "NDR" here returns full QED; halve later *)
   Do[
    pf[list_] := fac toC[contract[trG[list /. If[pj === "G", {mu -> idx[9], nu -> idx[9]}, {mu -> Pv, nu -> Pv}]], dim]];
    V = tr2[pf, phx[{{1, {mu, KP, s, LP, nu, L, s, K}, {1, 1, 1, 1, 1}}}, s, KL, un5[5]]];
    Sa = tr2[pf, phx[{{1, {mu, K, s, L, s, K, nu, KP}, {2, 1, 1, 0, 1}}}, s, KL, un5[5]]];
    Sb = tr2[pf, phx[{{1, {mu, K, nu, KP, s, LP, s, KP}, {1, 2, 0, 1, 1}}}, s, KL, un5[5]]];
    one = -wick1[pf[{mu, K, nu, KP}], {1, 1}];
    onek = -wick1[pf[{mu, K, nu, KP}] ksq, {2, 1}];
    onekp = -wick1[pf[{mu, K, nu, KP}] qsq, {1, 2}];
    res[pj] = e2[V + Sa + Sb] + e1[cs (2 one + onek + onekp) + If[ddim, 0, cf (onek + onekp)]],
    {pj, {"G", "Q"}}];
   res];
Print["=========== photon self-energy, general xi ==========="];
rq = photon["NDR"];
Print["QED: Q (must vanish) = ", Simplify[rq["Q"]], ";  T_NDR = (1/2) G/(mp2 (3-2eps)) -> ", TN = cl[Normal[Series[(1/2) rq["G"]/(-P2 (3 - 2 eps)), {eps, 0, 0}]]]];
rb = photon["BMHV"];
{AA, BB} = {A, B} /. First[Solve[{rb["G"] == 4 A + B P2, rb["Q"] == A P2 + B P2^2}, {A, B}]];
Nx = Simplify[(AA + BB P2)/P2]; TB = cl[Simplify[-AA/P2]];
Print["BMHV: N(xi) = ", Factor[Nx], "    [2312.11291 Eq.(Sfct_2-Loop): S_fct coefficient (5 xi+17)/96 = N/2]   N/2 = ", Factor[Nx/2]];
Print["BMHV: T(xi) = ", TB];
Print["   [2312.11291 Eq.(Ssct_2-Loop): pole (2/3)(2+xi)/3]"];
dT = cl[Simplify[TN - TB]];
Print["T_NDR - T_BMHV = ", dT, ";  renormalised shift T_B^ren - T_N^ren = N - fin = ", Factor[Simplify[Nx - (dT /. eps -> Infinity)]], "   [referee: (199-61 xi)/216]"];

(* ================= fermion two-point function ================= *)
selfen[scheme_] := Module[{pf, t1, I1, IF, IP, IR, IC, IVP, vpterms, ct},
   setScheme[scheme];
   pf[list_] := toC[contract[trG[Join[{Pv}, list]], dim]]/(4 P^2);
   t1 = phx[{{1, {r, KP, r}, {1, 1}}}, r, K, un2[1]];
   I1 = -tr1[pf, t1];
   IF = -tr1[pf, Map[{#[[1]], #[[2]], #[[3]] + un2[2]} &, t1], qsq];
   ct = photonCT[];
   IP = -Sum[wick1[c[[1]] pf[If[c[[2]] === "g", {r, KP, r}, {K, KP, K}]], {2 + c[[3]], 1}], {c, ct}];
   IR = tr2[pf, phx[phx[{{1, {r, KP, s, LP, s, KP, r}, {1, 2, 0, 1, 1}}}, r, K, un5[1]], s, KL, un5[5]]];
   IC = tr2[pf, phx[phx[{{1, {s, mL, r, KL, s, KP, r}, {1, 1, 1, 1, 1}}}, r, K, un5[1]], s, LP, un5[4]]];
   vpterms = {{1, {r, KP, s}, {r, L, s, LK}, 0}, {gx, {K, KP, s}, {K, L, s, LK}, 1}, {gx, {r, KP, K}, {r, L, K, LK}, 1}, {gx^2, {K, KP, K}, {K, L, K, LK}, 2}};
   IVP = Sum[t[[1]] wick2[toC[contract[trG[Join[{Pv}, t[[2]]]] (-1/2) trG[t[[3]]], dim]]/(4 P^2), {2 + t[[4]], 1, 1, 0, 1}], {t, vpterms}];
   <|"s1" -> e1[I1], "Y4" -> e2[IR + IC] + e1[(cs + If[ddim, 0, cf]) IF + 2 cs I1], "Y2" -> e2[IVP] + e1[IP]|>];
Print["=========== fermion two-point function, general xi ==========="];
sb = selfen["BMHV"]; sn = selfen["NDR"];
s1B = sb["s1"] + cs + cf; s1N = sn["s1"] + cs;
Print["one loop renormalised: s_B^R = ", cl[s1B], "   s_N^R = ", cl[s1N], "   z1 = ", z1 = Factor[Simplify[s1B - s1N]]];
Print["Y^4:      s_B = ", cl[sb["Y4"]]]; Print["          s_N = ", cl[sn["Y4"]]];
Print["          s_B - s_N - z1 s_N^R(1) = ", d4 = cl[Simplify[sb["Y4"] - sn["Y4"] - z1 s1N]]];
Print["Y^2TrY^2: s_B = ", cl[sb["Y2"]]]; Print["          s_N = ", cl[sn["Y2"]]];
Print["          s_B - s_N = ", d2 = cl[Simplify[sb["Y2"] - sn["Y2"]]]];

(* ================= fermion Ward identity (defect identity) ================= *)
Print["=========== Ward-identity violation, general xi (BMHV) ==========="];
setScheme["BMHV"];
qb2 = mdot[kv + pv, kv + pv];
ward[pj_] := Module[{pf, t1, X1, Fdef, Fmis, PX, ct, Rr, Cc, VP, vpt},
   pf[list_] := If[pj === "G", toC[contract[trG[Join[{idx[9]}, list /. mu -> idx[9]]], 4]], toC[contract[trG[Join[{Pv}, list /. mu -> Pv]], 4]]];
   t1 = phx[{{1, {r, mu, r}, {1, 2}}}, r, K, un2[1]];
   X1 = -tr1[pf, t1, h11];
   Fdef = 2 (-tr1[pf, Map[{#[[1]], #[[2]], #[[3]] + un2[2]} &, t1], h11 qb2]);
   Fmis = tr1[pf, phx[{{1, {r, KP, mu, KP, r}, {1, 2}}}, r, K, un2[1]]];
   ct = photonCT[];
   PX = -Sum[wick1[c[[1]] pf[If[c[[2]] === "g", {r, mu, r}, {K, mu, K}]] h11, {2 + c[[3]], 2}], {c, ct}];
   Rr = tr2[pf, phx[phx[{{1, {r, mu, s, LP, s, KP, r}, {1, 3, 0, 1, 1}}, {1, {r, KP, s, LP, s, mu, r}, {1, 3, 0, 1, 1}}}, r, K, un5[1]], s, KL, un5[5]], h11]
      + tr2[pf, phx[phx[{{1, {r, KP, s, mu, s, KP, r}, {1, 2, 0, 2, 1}}}, r, K, un5[1]], s, KL, un5[5]], h22];
   Cc = tr2[pf, phx[phx[{{1, {s, mL, r, KL, s, mu, r}, {1, 2, 1, 1, 1}}}, r, K, un5[1]], s, LP, un5[4]], h11]
      + tr2[pf, phx[phx[{{1, {s, mL, r, mu, s, KP, r}, {1, 1, 1, 1, 2}}}, r, K, un5[1]], s, LP, un5[4]], hKL]
      + tr2[pf, phx[phx[{{1, {s, mu, r, KL, s, KP, r}, {1, 1, 2, 1, 1}}}, r, K, un5[1]], s, LP, un5[4]], h22];
   vpt = {{1, {r, mu, s}, {r, L, s, LK}, 0}, {gx, {K, mu, s}, {K, L, s, LK}, 1}, {gx, {r, mu, K}, {r, L, K, LK}, 1}, {gx^2, {K, mu, K}, {K, L, K, LK}, 2}};
   VP = Sum[t[[1]] wick2[toC[contract[If[pj === "G", trG[Join[{idx[9]}, t[[2]] /. mu -> idx[9]]], trG[Join[{Pv}, t[[2]] /. mu -> Pv]]] (-1/2) trG[t[[3]]], 4]] h11, {2 + t[[4]], 2, 1, 0, 1}], {t, vpt}];
   <|"X1" -> e1[X1], "Y4" -> e2[Rr + Cc] + e1[(cs + cf) Fdef + cf Fmis + 2 cs X1], "Y2" -> e2[VP] + e1[PX]|>];
wG = ward["G"]; wQ = ward["Q"];
xy[G_, Q_] := Module[{x, y}, Simplify[{x, y} /. First[Solve[{G == 16 x + 4 y, Q == 4 P2 x + 4 P2 y}, {x, y}]]]];
Print["one loop: {x,y} = ", xy[wG["X1"], wQ["X1"]], "   [expected (5+xi)/6, 0]"];
v4 = xy[wG["Y4"], wQ["Y4"]]; v2 = xy[wG["Y2"], wQ["Y2"]];
Print["Y^4:      x = ", cl[v4[[1]]], "   y = ", v4[[2]]];
Print["   2312.11291: pole -xi(17+3xi)/(24 eps); finite -(3xi^2+519xi+4558)/1440.   difference: ", Simplify[v4[[1]] - (-xi (17 + 3 xi)/(24 eps) - (3 xi^2 + 519 xi + 4558)/1440)]];
Print["Y^2TrY^2: x = ", cl[v2[[1]]], "   y = ", v2[[2]]];
Print["   2312.11291: pole +(153+4xi+3xi^2)/(720 eps); finite +(471xi^2-92xi+1221)/43200.   difference: ", Simplify[v2[[1]] - ((153 + 4 xi + 3 xi^2)/(720 eps) + (471 xi^2 - 92 xi + 1221)/43200)]];
Print["=========== conversion constants ==========="];
c0[x_] := Coefficient[Expand[x], eps, 0];
Print["z2(Y^4) = ", Factor[Simplify[c0[d4] + c0[v4[[1]]]]], "    z2(Y^2TrY^2) = ", Factor[Simplify[c0[d2] + c0[v2[[1]]]]], "    (xi=1: ", Simplify[c0[d4] + c0[v4[[1]]]] /. xi -> 1, ", ", Simplify[c0[d2] + c0[v2[[1]]]] /. xi -> 1, ")"];
(* anomalous dimensions from the renormalised two-point functions:  mu d/dmu Gamma: (-2 d/dL + beta d/de + beta_xi d/dxi - 2 gamma)(1+s)=0,
   beta_e/e = (2/3) a TrY^2, beta_xi = -(4/3) a TrY^2 xi  ->  2 gamma_2[Y^2TrY^2] = -2 dL s2 + (4/3)(s1 - xi d s1/dxi) *)
g2[s1_, s2_] := Simplify[-D[s2 /. eps -> Infinity, Lp] + (2/3) (s1 - xi D[s1, xi])];
Print["gamma_psi^(2)[Y^2 TrY^2]:  BMHV = ", gB = g2[s1B, sb["Y2"]], "   NDR = ", gN = g2[s1N, sn["Y2"]], "   difference = ", Simplify[gB - gN]];
(* Y^4: 2 gamma_2 = -2 dL s2 - 2 gamma_1 s1 at L=0, gamma_1 = xi *)
g4[s1_, s2_] := Simplify[(-D[c0[s2], Lp] - xi s1) /. Lp -> 0];
Print["gamma_psi^(2)[Y^4]:        BMHV = ", g4[s1B, sb["Y4"]], "   NDR = ", g4[s1N, sn["Y4"]]];
Print["   2208.09006 Eq.(2loopRGE) (xi=1): gamma_psi^(2) = -( (2/9) TrY^2 Y^2 + (3/2) Y^4 );  Machacek-Vaughn (naive gamma5, as quoted there): -1 and -3/2"];
