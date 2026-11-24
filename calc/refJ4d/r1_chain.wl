(* Referee J4d (refJ4d): independent recomputation of the bubble-chain class x[Y^2 (TrY^2)^L-1]
   at one, two and three loops, by (i) exact direct d-dimensional evaluation at p != 0 and
   (ii) the subtracted mode rule (4D outer loop at fixed hat mass, weights 1/(1+j), normalisation
   e^{eps gE}/Gamma(1-eps)).  Euclidean, own derivation; no worker code used.
   Conventions: measure e^{eps gE} d^dk/pi^{d/2} per loop; units a = g^2/(16 pi^2).
   Site identity: the zero-momentum current on the open line gives (up to the overall constant N,
   fixed by x^(1) = (5+xi)/6)  X^mu = N Int qh^2/(q^2)^2 gb^nu gb^mu gb^rho D_{nu rho}(k), k = q - p.
   Bubble (Weyl, bar vertices): Pi_eff = Pb(eps) (k^2)^-eps [2(gb kb^2 - kb kb) + gb (eps kb^2 + kh^2)/(1-eps)],
   Pb = 2 e^{eps gE} Gamma(eps) Gamma(2-eps)^2/Gamma(4-2eps).  -K Pi = -(1/(3eps))[2 T + gb kh^2],
   restoring finite counterterm F = -(1/3) gb kb^2.  Dressed propagator D = D0 Sum (-Pi_R D0)^m. *)

ord = 1;  (* keep eps^ord beyond eps^0 internally *)
Pb = 2 Exp[EulerGamma ep] Gamma[ep] Gamma[2 - ep]^2/Gamma[4 - 2 ep];
K2 = kb2 + kh2;
mult[{a1_, b1_}, {a2_, b2_}] := {a1 a2, a1 b2 + b1 a2 + b1 b2 kb2};
D0 = {1/K2, -(1 - xi)/K2^2};
bub = Pb {2 kb2 + (ep kb2 + kh2)/(1 - ep), -2};          (* times (K2)^-ep : weight tag w=1 *)
ctt = -(1/(3 ep)) {2 kb2 + kh2, -2} + {-(1/3) kb2, 0};      (* -K b + F : w = 0 *)

(* forest terms: list of {w, {alpha, beta}} *)
chain[0] := {{0, D0}};
chain[m_] := Module[{prev = chain[m - 1], out = {}},
  Do[ out = Join[out, {{pr[[1]] + 1, -mult[mult[pr[[2]], bub], D0]},
                       {pr[[1]], -mult[mult[pr[[2]], ctt], D0]}}], {pr, prev}];
  (* note D0 (-Pi D0)^m built as ((D0 (-Pi)) D0)...; matrix product is associative and commutative here *)
  out];

(* x and tensor parts of the integrand, as functions of kb2, kh2 *)
(* X = Int qh^2/(q^2)^2 [ (-2 al - be kb2) gb^mu + 2 be kb^mu kb-slash ] (K2)^-(w ep) *)

(* ---- direct d-dim one-loop integrals, outer loop k, q = k+p: (kh2)^a (K2)^(-b) /((k+p)^2)^2 ---- *)
dd = 4 - 2 ep; nn = -2 ep;
hatfac[a_] := Pochhammer[nn/2, a];   (* Gamma(n/2+a)/Gamma(n/2) *)
J0[a_, b_] := If[IntegerQ[b] && b <= 0, 0,
   With[{E1 = dd/2 + a - 2 - b},
    Exp[EulerGamma ep] hatfac[a] Gamma[2 + b - a - dd/2]/Gamma[b] Beta[2 + E1, b + E1] pp^E1]];
J2g[a_, b_] := If[IntegerQ[b] && b <= 0, 0,
   With[{E2 = dd/2 + a + 1 - 2 - b},
    Exp[EulerGamma ep] (1/4) hatfac[a] 2 Gamma[dd/2]/Gamma[dd/2 + a + 1] *
     Gamma[a + 1 + dd/2] Gamma[2 + b - a - 1 - dd/2]/(Gamma[dd/2] Gamma[b]) Beta[2 + E2, b + E2] pp^E2]];
J2p[a_, b_] := If[IntegerQ[b] && b <= 0, 0,
   With[{E1 = dd/2 + a - 2 - b},
    Exp[EulerGamma ep] hatfac[a] Gamma[2 + b - a - dd/2]/Gamma[b] Beta[4 + E1, b + E1] pp^E1]];

monos[expr_] := Module[{e = Expand[(expr /. kb2 -> kk - kh2)], terms},
  terms = If[Head[e] === Plus, List @@ e, {e}];
  Select[Map[Module[{t = #, a, c}, a = Exponent[t, kh2]; c = Exponent[t /. kh2 -> 1, kk];
       {Simplify[t/(kh2^a kk^c)], a, c}] &, terms], #[[1]] =!= 0 &]];

direct[term_] := Module[{w = term[[1]], al = term[[2, 1]], be = term[[2, 2]], sx, tb, xres, yres},
  sx = Together[(-2 al - be kb2)]; tb = Together[2 be];
  xres = Total[Map[#[[1]] J0[#[[2]] + 1, -#[[3]] + w ep] &, monos[sx]]] +
         Total[Map[#[[1]] J2g[#[[2]] + 1, -#[[3]] + w ep] &, monos[tb]]];
  yres = Total[Map[#[[1]] J2p[#[[2]] + 1, -#[[3]] + w ep] &, monos[tb]]] pp;
  {xres, yres}];

(* ---- rule: p = 0, fixed s = kh2, 4D outer loop, delta-regulated monomials ---- *)
(* x-integrand at p=0: s/(t+s)^2 [ -2 al - be t + 2 be t/4 ] (t+s)^-(w ep), t = kb2 *)
tint[a_, nexp_] := (1/Gamma[2 - dl]) Beta[2 - dl + a, nexp - 2 + dl - a] ss^(2 - dl + a - nexp);
rulec[term_] := Module[{w = term[[1]], al = term[[2, 1]], be = term[[2, 2]], f, e, terms},
  f = (kh2/K2^2) (-2 al - be kb2 + be kb2/2);

  (* express as sum of t^a (t+s)^-N with numerator polynomial: substitute t = u - s *)
  e = Expand[Together[f /. kh2 -> ss] /. kb2 -> u - ss];
  terms = If[Head[e] === Plus, List @@ e, {e}];
  (* each term: coef * ss^i * u^j ; u = t + s; rewrite ss^i u^j t^0 -> need t-power 0 *)
  Total[Map[Module[{t1 = #, j}, j = Exponent[t1, u];
      (t1/u^j) If[True,
         (* Int dt t^(1-dl) u^j u^(-w ep) = Int t^(1-dl) (t+s)^(-(-j + w ep)) *)
         tint[0, -j + w ep], 0]] &, terms]]];

ser[x_, o_] := Normal[Series[x, {ep, 0, o}]];

run[m_] := Module[{terms = chain[m], dir, cw, xr, xl, res},
  dir = Total[Map[direct, terms]];
  dir = {ser[dir[[1]] /. pp -> Exp[LL], 0], ser[dir[[2]] /. pp -> Exp[LL], 0]};
  dir = Simplify /@ Expand /@ dir;
  cw = Table[Module[{c = Total[Map[rulec, Select[terms, #[[1]] == w &]]]},
      c = Normal[Series[c, {dl, 0, 0}]];
      If[!FreeQ[c, dl], Print["  WARNING delta left"]];
      c = c /. ss -> 1; c], {w, 0, m}];
  cw = Map[Simplify[ser[#, 0]] &, cw];
  xr = Simplify[Expand[ser[Exp[EulerGamma ep]/Gamma[1 - ep] (-Sum[cw[[w + 1]]/(1 + w), {w, 0, m}]), 0]]];
  xl = Simplify[ser[-Total[cw], 0]];
  Print["===== loops = ", m + 1];
  Do[Print["  c_", w, " = ", Collect[cw[[w + 1]], ep, Factor]], {w, 0, m}];
  Print["  direct x = ", Collect[dir[[1]], {ep, LL}, Factor]];
  Print["  direct y = ", Collect[dir[[2]], {ep, LL}, Factor]];
  Print["  rule   x = ", Collect[xr, ep, Factor]];
  Print["  direct - rule = ", Simplify[dir[[1]] - xr]];
  Print["  rule without normalisation - rule = ",
    Simplify[ser[-Sum[cw[[w + 1]]/(1 + w), {w, 0, m}], 0] - xr]];
  Print["  literal (all weights 1) x = ", Collect[xl, ep, Factor]];
  {dir, cw, xr}];

r1 = run[0];
r2 = run[1];
Print["  Paper II/index two-loop x[Y^2TrY^2] - rule = ",
  Simplify[r2[[3]] - ((153 + 4 xi + 3 xi^2)/(720 ep) + (471 xi^2 - 92 xi + 1221)/43200)]];
r3 = run[2];
Print["  xi=1: rule x = ", Expand[r3[[3]] /. xi -> 1]];
Print["  Paper II (13/162 ep^-2 + 113/1944 ep^-1 - 1993/23328) - rule(xi=1) = ",
  Simplify[(13/(162 ep^2) + 113/(1944 ep) - 1993/23328) - (r3[[3]] /. xi -> 1)]];
Print["  worker general-xi x - rule = ",
  Simplify[r3[[3]] - ((4 xi^3 + 9 xi^2 + 12 xi + 1795)/(22680 ep^2) +
       (5756 xi^3 + 2871 xi^2 - 3312 xi + 548385)/(9525600 ep) +
       (6193804 xi^3 - 1892061 xi^2 - 3624408 xi - 342476835)/4000752000)]];
Print["  leading poles of c_j (eps^-2): ", Table[Coefficient[r3[[2, w + 1]], ep, -2], {w, 0, 2}]];
