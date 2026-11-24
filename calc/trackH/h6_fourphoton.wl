(* Two-loop four-photon finite counterterm (Tr Y^6) by infrared rearrangement: zero external momenta, auxiliary mass m in
   the fermion DENOMINATORS only (photon massless, Feynman gauge), two-loop vacuum integrals in closed form.
   Method.  B = BMHV integrand (four-dimensional numerators), V = same diagrams and same denominators with d-dimensional
   numerators (anticommuting gamma5).  V - B consists of terms with evanescent numerators only; after one-loop
   counterterm insertions (B: -xi/eps kinetic+vertex and (5+xi)/6 kinetic; V: -xi/eps kinetic+vertex) it must be a
   mass-independent local constant (tested below: no log m^2).  Massless V is gauge invariant, so the finite
   counterterm vertex equals LIM (V-B).  The auxiliary mass breaks gauge invariance of V and of B separately
   (e.g. an m^2 Abar^2 term), but those terms are separated by dimension: m^2 A^2 for the two-point function, nothing
   for the four-point function.
   Validation by the same method: one-loop 1/12 (Tr Y^4), two-loop two-point function expanded to O(p^2):
   non-transverse 11/24 and T_V - T_B = 1/(3 eps) - 13/72 (results of h1 with massless propagators).
   Conventions: D_k = m^2 - k^2, D_l = m^2 - l^2, D_3 = -(k-l)^2; measure e^{eps gamma} d^dk/(i pi^{d/2}); msq = m^2. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "h_engine.wl"}]];
(* ---------- vacuum integrals ---------- *)
gamv[x_] := Module[{n = x /. eps -> 0, c = Coefficient[x, eps]}, If[c === 0 && n <= 0, ComplexInfinity, gam[x]]];
tadv[D_, a_] := If[a <= 0, 0, gam[a - D/2]/Gamma[a] msq^(D/2 - a)];
T2v[D_, a_, b_, c_] := Which[a <= 0 || b <= 0, 0, c == 0, tadv[D, a] tadv[D, b],
   True, msq^(D - a - b - c) gam[a + c - D/2] gam[b + c - D/2] gam[D/2 - c] gam[a + b + c - D]/(Gamma[a] Gamma[b] gam[D/2] gam[a + b + 2 c - D])];
(* numerical test of the closed form with an IBP identity not used anywhere:
   (D - 2a - c) T(a,b,c) + 2 a m^2 T(a+1,b,c) - c [T(a-1,b,c+1) - T(a,b-1,c+1)] = 0 *)
T2n[D_, a_, b_, c_] := If[a <= 0 || b <= 0, 0, If[c == 0, Gamma[a - D/2]/Gamma[a] Gamma[b - D/2]/Gamma[b],
    Gamma[a + c - D/2] Gamma[b + c - D/2] Gamma[D/2 - c] Gamma[a + b + c - D]/(Gamma[a] Gamma[b] Gamma[D/2] Gamma[a + b + 2 c - D])]];
Print["IBP test of the two-loop vacuum formula (should be ~0): ",
  Table[With[{D = 3.7`40 + 2 mm}, ((D - 2 a - c) T2n[D, a, b, c] + 2 a T2n[D, a + 1, b, c] - c (T2n[D, a - 1, b, c + 1] - T2n[D, a, b - 1, c + 1]))/T2n[D, a, b, c]],
    {mm, 0, 1}, {a, 1, 3}, {b, 1, 2}, {c, 1, 2}] // Flatten // Abs // Max];
serv[x_] := Module[{y, gg}, If[x === 0, Return[0]]; y = Together[x /. GG[_] -> 1]; gg = Cancel[x/(x /. GG[_] -> 1)];
   Which[gg === GG[1]^2, y BV2, gg === GG[1], y BV1, True, Print["unknown structure ", gg]; Abort[]]];
BVser = {BV1 -> Series[Gamma[1 + eps], {eps, 0, 6}], BV2 -> Series[Gamma[1 + eps]^2, {eps, 0, 6}]};
wickv2[num_, a_List] := Module[{O, cur, tot, j, poly, rules, u, x, xs, adj},
   xs = Array[x, 3]; adj = {{x[2] + x[3], x[3]}, {x[3], x[1] + x[3]}};
   O[f_] := Expand[-(u/4) (adj[[1, 1]] (lapBar[f, kv, kv] + lapH11[f]) + 2 adj[[1, 2]] (lapBar[f, kv, lv] + lapH12[f]) + adj[[2, 2]] (lapBar[f, lv, lv] + lapH22[f]))];
   cur = Expand[num]; tot = cur; j = 1;
   While[cur =!= 0, cur = O[cur]/j; tot += cur; j++];
   poly = Expand[tot /. {h11 -> 0, h12 -> 0, h22 -> 0} /. Thread[kv -> 0] /. Thread[lv -> 0]];
   If[poly === 0, Return[0]];
   rules = CoefficientRules[poly, Join[{u}, xs]];
   Collect[Sum[Module[{m = rr[[1, 1]], n = rr[[1, 2 ;; 4]], aa}, aa = a + n;
      rr[[2]] Product[Pochhammer[a[[i]], n[[i]]], {i, 3}] (serv[T2v[4 + 2 m - 2 eps, aa[[1]], aa[[2]], aa[[3]]] /. msq -> 1] msq^(4 + 2 m - Total[aa]))], {rr, rules}], {BV2, msq}, Together]];
wickv1[num_, a_Integer] := Module[{O, cur, tot, j, poly, rules, u, x},
   O[f_] := Expand[-(u/4) (lapBar[f, kv, kv] + 2 nh D[f, h11] + 4 h11 D[f, {h11, 2}])];
   cur = Expand[num]; tot = cur; j = 1;
   While[cur =!= 0, cur = O[cur]/j; tot += cur; j++];
   poly = Expand[tot /. h11 -> 0 /. Thread[kv -> 0]];
   If[poly === 0, Return[0]];
   rules = CoefficientRules[poly, {u}];   (* one loop: A = x1, <kk> = -(1/2)(1/x1) g; 1/x1 lowers the index and shifts D by 2:  u^m -> tad(D+2m, a) *)
   Collect[Sum[rr[[2]] (serv[tadv[4 + 2 rr[[1, 1]] - 2 eps, a] /. msq -> 1] msq^(2 + rr[[1, 1]] - a)), {rr, rules}], {BV1, msq}, Together]];
(* note on wickv1: with a single line, U = x1, and exp(-x1 D) x1^{a-1} U^{-D/2-m} = x1^{a-1-m} x1^{-D/2}: equivalently index a in D+2m with Gamma(a) normalisation kept, i.e. tad(D+2m,a). *)
ev2[x_] := Normal[Series[Exp[2 eps EulerGamma] (x /. BVser) /. msq -> Exp[Lm]^1 /. Exp[Lm]^(pw_) :> Exp[pw Lm], {eps, 0, 0}]];
(* keep m-dependence explicit: msq^(n - 2 eps) -> msq^n Exp[-2 eps Lm] *)
exm[x_, loops_] := Module[{y = Expand[x /. BVser // Normal]}, y];
fin2[x_] := Module[{y}, y = x /. msq^(pw_) :> (MM^(pw /. eps -> 0) Exp[Coefficient[pw, eps] eps Lm]) /. msq -> MM;
   Normal[Series[Exp[2 eps EulerGamma] (y /. BVser), {eps, 0, 0}]]];
fin1[x_, o_ : 0] := Module[{y}, y = x /. msq^(pw_) :> (MM^(pw /. eps -> 0) Exp[Coefficient[pw, eps] eps Lm]) /. msq -> MM;
   Normal[Series[Exp[eps EulerGamma] (y /. BVser), {eps, 0, o}]]];

(* ---------- kinematics and traces ---------- *)
pv = {P, 0, 0, 0}; av = {al, 0, 0, 0};
comp[K] = kv; comp[L] = lv; comp[Pv] = pv; comp[Av] = av; comp[KP] = kv + tt pv; comp[LP] = lv + tt pv; comp[KL] = kv - lv;
hc[K] = {1, 0}; hc[KP] = {1, 0}; hc[L] = {0, 1}; hc[LP] = {0, 1}; hc[KL] = {1, -1}; hc[Pv] = {0, 0}; hc[Av] = {0, 0};
hpair[a_, b_] := hc[a][[1]] hc[b][[1]] h11 + (hc[a][[1]] hc[b][[2]] + hc[a][[2]] hc[b][[1]]) h12 + hc[a][[2]] hc[b][[2]] h22;
r = idx[1]; s = idx[2];
setScheme[scheme_] := ({dim, ddim} = If[scheme === "V", {4 - 2 eps, True}, {4, False}];
   toC[expr_] := expr /. pr[a_, b_] :> (mdot[comp[a], comp[b]] + If[ddim, hpair[a, b], 0]);
   ksq = mdot[kv, kv] + If[ddim, h11, 0];);

(* ================= four-photon function, constant background a ================= *)
(* W = effective action density; counterterm c (a^2)^2 <-> W.  Units: one loop e^4 TrY^4/(16 pi^2), two loops e^6 TrY^6/(256 pi^4).
   W1 = -(1/8) Int' tr[(a k)^4]/D^4
   W2 = (1/2) Sum_j Int Int' (1/2) tr[g^r k (a k)^j g_r l (a l)^(4-j)]/(D_k^(j+1) D_l^(5-j) D_3)
   Wkin = -c_kin (1/2) Int' tr[k k (a k)^4]/D^5,   Wvert = -c_vert (1/2) Int' tr[(a k)^4]/D^4 *)
rep[x_, n_] := Flatten[Table[x, {n}]];
bg[n_, scheme_] := Module[{tf, w1, w2, wkin, wvert},
   setScheme[scheme];
   tf[list_] := toC[contract[trG[list], dim]];
   w1 = -(1/(2 n)) wickv1[tf[rep[{Av, K}, n]], n];
   w2 = (1/2) Sum[wickv2[(1/2) tf[Join[{r, K}, rep[{Av, K}, j], {r, L}, rep[{Av, L}, n - j]]], {j + 1, n + 1 - j, 1}], {j, 0, n}];
   wkin = -(1/2) wickv1[tf[Join[{K, K}, rep[{Av, K}, n]]], n + 1];
   wvert = -(1/2) wickv1[tf[rep[{Av, K}, n]], n];
   <|"w1" -> w1, "w2" -> w2, "kin" -> wkin, "vert" -> wvert|>];
total[b_, ckin_, cvert_] := fin2[b["w2"]] + fin1[ckin b["kin"] + cvert b["vert"]];
cl[x_] := Collect[x, {eps, Lm, MM}, Simplify];
Print["=========== four-photon function ==========="];
bV = bg[4, "V"]; bB = bg[4, "B"];
Print["one loop: W1_V - W1_B = ", Simplify[fin1[bV["w1"] - bB["w1"]]/al^4], " (a^2)^2    [2109.11042 Eq.(Sfct1L): +1/12];  O(eps) term kept below"];
Print["   separately: W1_V = ", cl[fin1[bV["w1"]]/al^4], "   W1_B = ", cl[fin1[bB["w1"]]/al^4]];
tV = total[bV, -1/eps, -1/eps]; tB = total[bB, -1/eps + 1, -1/eps];
Print["two loops (subrenormalised): W_V = ", cl[tV/al^4]];
Print["                            W_B = ", cl[tB/al^4]];
Print["   pieces of V - B: genuine ", cl[fin2[bV["w2"] - bB["w2"]]/al^4], ";  singular CT ", cl[fin1[(-1/eps) (bV["kin"] + bV["vert"] - bB["kin"] - bB["vert"])]/al^4],
  ";  finite CT ", cl[fin1[-bB["kin"]]/al^4]];
Print["   mass-artifact term z1*(kin+vert)_V at eps^0 (see two-point section): ", cl[fin1[2 (bV["kin"] + bV["vert"])]/al^4], "   (must vanish for the constant to be regulator independent)"];
Print["RESULT  W_V - W_B = ", c4 = cl[Simplify[(tV - tB)/al^4]], "  (a^2)^2    [2312.11291 Eq.(Sfct_2-Loop) at xi=1: -3/16;  2109.11042 Eq.(Sfct2L): +3/8]"];

(* ================= cross-check of the generating-functional bookkeeping: n = 2 at zero momentum against explicit diagrams ===== *)
Print["=========== two-point function: bookkeeping check and O(p^2) validation ==========="];
(* explicit diagrams as in h1, massive fermion denominators, expanded in p to O(tt^2) *)
ik /: ik^n_ := ikp[n]; il /: il^n_ := ilp[n];
expd[sym_, mom_, n_] := Sum[Binomial[n + j - 1, j] (2 tt mdot[mom, pv] + tt^2 P^2)^j sym^(n + j), {j, 0, 2}];
twoPt[scheme_] := Module[{fac = 1/2, res = <||>, pf, term2, term1, cut, dkp, dlp},
   setScheme[scheme];
   cut[x_] := Normal[Series[x, {tt, 0, 2}]];
   (* denominators as formal symbols IK^a IL^b *)
   term2[num_, ak_, akp_, al_, alp_] := Module[{e, rules},
     e = Expand[cut[num Sum[Binomial[akp + j - 1, j] (2 tt mdot[kv, pv] + tt^2 P^2)^j IK^(ak + akp + j), {j, 0, 2}]
          If[alp == 0, IL^al, Sum[Binomial[alp + j - 1, j] (2 tt mdot[lv, pv] + tt^2 P^2)^j IL^(al + alp + j), {j, 0, 2}]]]];
     rules = CoefficientRules[e, {IK, IL}];
     Sum[wickv2[rr[[2]], {rr[[1, 1]], rr[[1, 2]], 1}], {rr, rules}]];
   term1[num_, ak_, akp_] := Module[{e, rules},
     e = Expand[cut[num Sum[Binomial[akp + j - 1, j] (2 tt mdot[kv, pv] + tt^2 P^2)^j IK^(ak + akp + j), {j, 0, 2}]]];
     rules = CoefficientRules[e, {IK}];
     Sum[wickv1[rr[[2]], rr[[1, 1]]], {rr, rules}]];
   Do[
    pf[list_] := fac toC[contract[trG[list /. If[pj === "G", {mu -> idx[9], nu -> idx[9]}, {mu -> Pv, nu -> Pv}]], dim]];
    res[pj] = <|
      "two" -> term2[pf[{mu, KP, s, LP, nu, L, s, K}], 1, 1, 1, 1] + term2[pf[{mu, K, s, L, s, K, nu, KP}], 2, 1, 1, 0]
         + term2[pf[{mu, K, nu, KP, s, LP, s, KP}], 1, 2, 0, 1],
      "one" -> -term1[pf[{mu, K, nu, KP}], 1, 1],
      "onek" -> -term1[pf[{mu, K, nu, KP}] ksq, 2, 1],
      "onekp" -> -term1[pf[{mu, K, nu, KP}] (mdot[kv + tt pv, kv + tt pv] + If[ddim, h11, 0]), 1, 2]|>,
    {pj, {"G", "Q"}}];
   res];
sub2[r2_, ckin_, cvert_] := fin2[r2["two"]] + fin1[cvert 2 r2["one"] + ckin (r2["onek"] + r2["onekp"])];
rV = twoPt["V"]; rB = twoPt["B"];
(* V - B, projections; "G" projection: V uses dimension d, B uses 4 *)
GV = sub2[rV["G"], -1/eps, -1/eps]; QV = sub2[rV["Q"], -1/eps, -1/eps];
GB = sub2[rB["G"], -1/eps + 1, -1/eps]; QB = sub2[rB["Q"], -1/eps + 1, -1/eps];
(* Pi^{mu nu} = A g + B p p (tt counts powers of p; Q carries an explicit P^2 from the contraction (pv not scaled)) *)
ABof[G_, Q_, dG_] := Module[{A, B}, {A, B} /. First[Solve[{G == dG A + B tt^2 P^2, Q == A P^2 + B tt^2 P^4}, {A, B}]]];
{AV, BVc} = ABof[GV, QV, 4 - 2 eps]; {AB, BBc} = ABof[GB, QB, 4];
AV = Normal[Series[AV, {eps, 0, 0}]]; BVc = Normal[Series[BVc, {eps, 0, 0}]];
Print["O(p^0): A_V = ", cl[Coefficient[AV, tt, 0]], "    A_B = ", cl[Coefficient[AB, tt, 0]]];
(* bookkeeping check: generating functional at n=2 gives W = (1/2) A(p=0) a^2 *)
b2V = bg[2, "V"]; b2B = bg[2, "B"];
Print["   generating functional n=2: 2W/a^2:  V ", cl[2 total[b2V, -1/eps, -1/eps]/al^2], "    B ", cl[2 total[b2B, -1/eps + 1, -1/eps]/al^2], "   (must equal A_V, A_B at p=0)"];
a2V = Coefficient[AV, tt, 2]/P^2; a2B = Coefficient[AB, tt, 2]/P^2; b0V = Coefficient[BVc, tt, 0]; b0B = Coefficient[BBc, tt, 0];
Print["O(p^2): non-transverse N = A_2 + B_0:  V: ", cl[Simplify[a2V + b0V]], "    B: ", cl[Simplify[a2B + b0B]], "    N_V - N_B = ", cl[Simplify[a2V + b0V - a2B - b0B]], "   [massless h1: N_B = 11/24, N_V = 0, i.e. -11/24]"];
Print["        transverse T = -A_2:  T_V - T_B = ", cl[Simplify[-a2V + a2B]], "   [massless h1: 1/(3 eps) - 13/72]"];
(* B^R = V^R composed with the one-loop finite field renormalisation z1 = 2 (h3).  With the auxiliary mass the kinetic
   insertion z1*kslash is not z1*(inverse propagator), which leaves  z1 * (2 one + onek + onekp)_V : zero for massless lines,
   a finite mass-independent TRANSVERSE term here (m^2 d/dm^2 of the one-loop logarithm). *)
corrG = fin1[2 (2 rV["G"]["one"] + rV["G"]["onek"] + rV["G"]["onekp"])]; corrQ = fin1[2 (2 rV["Q"]["one"] + rV["Q"]["onek"] + rV["Q"]["onekp"])];
{AC, BC} = ABof[corrG, corrQ, 4 - 2 eps]; AC = Normal[Series[AC, {eps, 0, 0}]]; BC = Normal[Series[BC, {eps, 0, 0}]];
a2C = Coefficient[AC, tt, 2]/P^2; b0C = Coefficient[BC, tt, 0];
Print["   z1-composition term: N part ", cl[Simplify[a2C + b0C]], ",  T part ", cl[Simplify[-a2C]]];
Print["   T_V - T_B + (z1 term) = ", cl[Simplify[-a2V + a2B - a2C]], "    N_V - N_B + (z1 term) = ", cl[Simplify[a2V + b0V - a2B - b0B + a2C + b0C]]];
