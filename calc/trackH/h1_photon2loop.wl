(* Two-loop photon self-energy: QED (= 2 x NDR chiral) and BMHV chiral QED with one-loop counterterms.
   Output units: i e^4 Tr(Y^4)/(256 pi^4); one-loop: i e^2 Tr(Y^2)/(16 pi^2).
   Pi^{mu nu} = A gbar^{mu nu} + B pbar^mu pbar^nu  (barred indices). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "h_engine.wl"}]];
comp[K] = kv; comp[L] = lv; comp[Pv] = {P, 0, 0, 0}; comp[KP] = kv + {P, 0, 0, 0}; comp[LP] = lv + {P, 0, 0, 0};
hatof[K] = 1; hatof[KP] = 1; hatof[L] = 2; hatof[LP] = 2; hatof[Pv] = 0;
hh[1, 1] = h11; hh[1, 2] = hh[2, 1] = h12; hh[2, 2] = h22; hh[0, _] = 0; hh[_, 0] = 0;
toComp[expr_, ddim_] := expr /. pr[a_, b_] :> (mdot[comp[a], comp[b]] + If[ddim, hh[hatof[a], hatof[b]], 0]);

(* projections: "G": contract mu,nu with metric (dimension dim); "Q": contract with pbar pbar *)
proj[list_, "G", dim_] := contract[trG[list /. {mu -> idx[9], nu -> idx[9], s -> idx[1]}], dim];
proj[list_, "Q", dim_] := contract[trG[list /. {mu -> Pv, nu -> Pv, s -> idx[1]}], dim];

run[scheme_, ph2val_] := Module[{dim, ddim, fac, num, tV, tSa, tSb, t1, two, one, onek, onekp, res, lgs, twoL, oneL, A, B, sol, G, Q, tot, AA, BB, eqs},
   {dim, ddim, fac} = If[scheme === "QED", {4 - 2 eps, True, 1}, {4, False, 1/2}];
   res = Association[];
   Do[
    num[list_] := fac toComp[proj[list, pj, dim], ddim];
    tV = wick2[num[{mu, KP, s, LP, nu, L, s, K}], {1, 1, 1, 1, 1}];
    tSa = wick2[num[{mu, K, s, L, s, K, nu, KP}], {2, 1, 1, 0, 1}];
    tSb = wick2[num[{mu, K, nu, KP, s, LP, s, KP}], {1, 2, 0, 1, 1}];
    t1 = num[{mu, K, nu, KP}];
    one = -wick1[t1, {1, 1}];
    onek = -wick1[t1 (mdot[kv, kv] + If[ddim, h11, 0]), {2, 1}];
    onekp = -wick1[t1 (mdot[comp[KP], comp[KP]] + If[ddim, h11, 0]), {1, 2}];
    res[pj] = <|"V" -> tV, "Sa" -> tSa, "Sb" -> tSb, "one" -> one, "onek" -> onek, "onekp" -> onekp|>,
    {pj, {"G", "Q"}}];
   res];

(* solve for A,B given G = dimG A + B P2, Q = A P2 + B P2^2 *)
AB[G_, Q_, dimG_] := Module[{A, B}, {A, B} /. First[Solve[{G == dimG A + B P2, Q == A P2 + B P2^2}, {A, B}]]];

fin[x_, ph2val_] := Module[{y},
   y = Normal[x] /. mp2 -> -(P2 + ph2) /. P -> Sqrt[P2] /. ph2 -> ph2val;
   y];
asm2[x_] := Series[Exp[2 eps EulerGamma] Exp[-2 eps Lp] (x /. Bser), {eps, 0, 0}];   (* Lp = log(-p^2) *)
asm1[x_] := Series[Exp[eps EulerGamma] Exp[-eps Lp] (x /. Bser), {eps, 0, 1}];
simp[x_] := Collect[Normal[x] /. mp2 -> -(P2 + ph2) /. P -> Sqrt[P2], {eps, Lp}, Simplify];

Print["=========== QED (d-dim numerators), phat=0 ==========="];
r = run["QED", 0];
Do[two[pj] = asm2[r[pj]["V"] + r[pj]["Sa"] + r[pj]["Sb"]]; onel[pj] = asm1[r[pj]["one"]], {pj, {"G", "Q"}}];
Print["one-loop G,Q: ", simp[onel["G"]] /. ph2 -> 0, "   ", simp[onel["Q"]] /. ph2 -> 0];
Print["two-loop Q (must vanish: transversality): ", simp[two["Q"]] /. ph2 -> 0];
Print["two-loop G: ", simp[two["G"]] /. ph2 -> 0];
(* transverse: Pi = T (p p - p^2 g):  G = T p^2 (1-d) *)
Tq = Series[Normal[two["G"]]/(mp2 (3 - 2 eps)) /. P -> Sqrt[P2] /. mp2 -> -P2, {eps, 0, 0}] // Normal // Simplify;
Print["QED two-loop T (coefficient of p^mu p^nu - p^2 g): ", Collect[Tq /. mp2 -> -P2, {eps, Lp}, Simplify]];
Print["   expected: 2/eps + 16*(55/48 - Zeta[3]) + (gamma-scheme const) - 4 Lp ; 16*(55/48-Zeta(3)) = ", N[16 (55/48 - Zeta[3])],
  "  got finite const = ", N[Tq /. {Lp -> 0, eps -> Infinity}]];
(* one-loop counterterm insertions cancel exactly in QED: check onek = -one *)
Print["QED CT cancellation, onek+one, onekp+one: ", Simplify[(r["G"]["onek"] + r["G"]["one"]) /. mp2 -> -P^2], " ", Simplify[(r["G"]["onekp"] + r["G"]["one"]) /. mp2 -> -P^2], "  (at phat=0)"];
TqQED = Tq;

Print["=========== BMHV chiral, general phat ==========="];
r = run["BMHV", ph2];
Do[
  two[pj] = r[pj]["V"] + r[pj]["Sa"] + r[pj]["Sb"];
  ctS[pj] = (-1/eps) (2 r[pj]["one"] + r[pj]["onek"] + r[pj]["onekp"]);
  ctF[pj] = (r[pj]["onek"] + r[pj]["onekp"]);
  , {pj, {"G", "Q"}}];
(* expansions: keep mp2 symbolic through the eps expansion, then expand in ph2 *)
full[x2_, x1_] := Normal[asm2[x2]] + Normal[Series[Exp[eps EulerGamma] Exp[-eps Lp] (x1 /. Bser), {eps, 0, 0}]];
pieces = <|"genuine" -> (full[two[#], 0] &), "singCT" -> (full[0, ctS[#]] &), "finCT" -> (full[0, ctF[#]] &),
   "total" -> (full[two[#], ctS[#] + ctF[#]] &)|>;
Do[
  G = pieces[nm]["G"] /. mp2 -> -(P2 + ph2) /. P -> Sqrt[P2];
  Q = pieces[nm]["Q"] /. mp2 -> -(P2 + ph2) /. P -> Sqrt[P2];
  {AA, BB} = AB[G, Q, 4];
  (* expand to first order in ph2 *)
  AA = Normal[Series[AA, {ph2, 0, 1}]]; BB = Normal[Series[BB, {ph2, 0, 0}]];
  Print["--- ", nm, " ---"];
  Print[" B        = ", Collect[BB, {eps, Lp}, Simplify]];
  Print[" A + B P2 = ", Collect[Expand[AA + BB P2], {ph2, eps, Lp}, Simplify]];
  If[nm === "total", Atot = AA; Btot = BB],
  {nm, {"genuine", "singCT", "finCT", "total"}}];
Print["=========== comparison ==========="];
Print["paper eq.(QGBSE): B_div = 2/(3 eps); (A + B pbar^2)_div = (17/(72 eps) - 1/(6 eps^2)) phat^2"];
Print["paper finite: non-transverse N = (A+B P2)/P2 at phat=0 : 11/24 ; S_fct^2 coefficient = N/2 = 11/48"];
Nfin = Simplify[(Atot + Btot P2)/P2 /. ph2 -> 0];
Print["computed N (phat=0) = ", Nfin];
(* transverse part: T = -A/P2 at phat = 0 *)
Tb = Collect[-Atot/P2 /. ph2 -> 0, {eps, Lp}, Simplify];
Print["BMHV transverse T = -A/pbar^2 = ", Tb];
Print["NDR  transverse T = QED/2      = ", Collect[TqQED/2, {eps, Lp}, Simplify]];
Print["T_NDR - T_BMHV = ", Collect[TqQED/2 - Tb, {eps, Lp}, Simplify], "  numerically ", N[TqQED/2 - Tb /. {eps -> 1, Lp -> 0}]];
