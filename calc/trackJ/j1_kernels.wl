(* Track J, script 1: large-mass (m^0) coefficient of the CKS/PV Jacobian
     J_m[alpha;R,L] = i m Tr[ alpha_A gamma5 (D + m)^(-1) ],   D = gamma_mu (d_mu + i R_mu P_R + i L_mu P_L)
   as colour-ordered kernels.  Euclidean, hermitian gammas.
     J^(n) = sum_chi Int tr_c[ alpha_A X^{chi1}_{mu1}(p1) ... X^{chin}_{mun}(pn) ] K^{chi}_{mu1..mun}(p1..pn)
     K = i m (-1)^n i^n Int d^dk/(2pi)^d tr_D[ g5 S(k+P1) g_mu1 P_chi1 S(k+P2) ... g_mun P_chin S(k) ],
     S(q) = (m - i qslash)/(q^2+m^2),  P_j = p_j+...+p_n   (fields X(x) = Int_p e^{ipx} X(p)).
   Only the term of total dimension d (order d-n in external momenta) is kept: it is m-independent
   and UV convergent term by term (asserted).  Output: units 1/(4 pi)^(d/2). *)
dim = ToExpression[$ScriptCommandLine[[2]]];
If[dim == 4,
  s1 = {{0,1},{1,0}}; s2 = {{0,-I},{I,0}}; s3 = {{1,0},{0,-1}}; id2 = IdentityMatrix[2];
  gam = {KroneckerProduct[s1, s1], KroneckerProduct[s1, s2], KroneckerProduct[s1, s3], KroneckerProduct[s2, id2]};
  g5 = gam[[1]].gam[[2]].gam[[3]].gam[[4]],
  gam = {{{0,1},{1,0}}, {{0,-I},{I,0}}};
  g5 = -I gam[[1]].gam[[2]]];
nd = Length[g5]; id = IdentityMatrix[nd];
Do[If[gam[[i]].gam[[j]] + gam[[j]].gam[[i]] =!= 2 KroneckerDelta[i, j] id, Print["CLIFFORD FAIL"]; Quit[1]], {i, dim}, {j, dim}];
If[g5.g5 =!= id || ConjugateTranspose[g5] =!= g5, Print["g5 FAIL"]; Quit[1]];
proj["R"] = (id + g5)/2; proj["L"] = (id - g5)/2;
Print["dim=", dim, "  tr[g5 g1..gd] = ", Tr[g5.Apply[Dot, gam]]];
kv = Array[k, dim]; sl[v_] := Sum[v[[i]] gam[[i]], {i, dim}];
angular[exps_] := Module[{s = Total[exps]/2}, If[AnyTrue[exps, OddQ], 0,
    Product[(e - 1)!!, {e, exps}]/Product[dim + 2 j, {j, 0, s - 1}]]];
(* radial integral in units 1/(4pi)^(d/2) *)
radial[s_, nn_] := (If[nn - s - dim/2 <= 0, Print["DIVERGENT TERM ", {s, nn}]; Quit[1]];
   m^(dim + 2 s - 2 nn) Gamma[s + dim/2] Gamma[nn - s - dim/2]/(Gamma[nn] Gamma[dim/2]));
integrate[poly_] := Module[{rules = CoefficientRules[poly, Join[kv, {X}]]},
   Total[(Module[{ex = Most[#[[1]]], nn = Last[#[[1]]]},
        #[[2]] angular[ex] radial[Total[ex]/2, nn]]) & /@ rules]];
tr1[e_, ord_] := Module[{ee = Expand[e]}, Sum[Coefficient[ee, t, q] t^q, {q, 0, ord}]];
trunc[expr_, ord_] := If[ListQ[expr], Map[tr1[#, ord] &, expr, {2}], tr1[expr, ord]];
kernel[n_, chis_, mus_] := Module[{ord = dim - n, pv, P, num, denser, mat, dprod, full, res},
   pv = Table[Array[p[j], dim], {j, n}];
   P = Table[If[j <= n, Total[pv[[j ;; n]]], ConstantArray[0, dim]], {j, n + 1}];
   num = Table[m id - I (sl[kv] + t sl[P[[j]]]), {j, n + 1}];
   denser = Table[X + Sum[(-1)^a (2 t kv.P[[j]] + t^2 P[[j]].P[[j]])^a X^(a + 1), {a, 1, ord}], {j, n + 1}];
   mat = g5.num[[1]];
   Do[mat = trunc[Expand[mat.gam[[mus[[j]]]].proj[chis[[j]]].num[[j + 1]]], ord], {j, n}];
   dprod = 1; Do[dprod = trunc[Expand[dprod denser[[j]]], ord], {j, n + 1}];
   full = Coefficient[Expand[Tr[mat] dprod], t, ord];
   res = Simplify[I m (-1)^n I^n integrate[Expand[full]]];
   If[! FreeQ[res, m], Print["m-DEPENDENCE in kernel ", {n, chis, mus}, res]; Quit[1]];
   Expand[res]];
nmax = If[dim == 4, 4, 2];
out = {};
Do[
  Do[
   Do[
    Module[{val = kernel[n, chis, mus], pvars = Flatten[Table[Array[p[j], dim], {j, n}]]},
     If[val =!= 0,
      AppendTo[out, {n, StringJoin[chis], mus - 1,
        ({#[[1]], ToString[Re[#[[2]]], InputForm], ToString[Im[#[[2]]], InputForm]}) & /@ CoefficientRules[val, pvars]}]]],
    {mus, Tuples[Range[dim], n]}],
   {chis, Tuples[{"R", "L"}, n]}];
  Print["done n=", n, "  nonzero entries so far: ", Length[out]],
  {n, 1, nmax}];
Export["kernels_d" <> ToString[dim] <> ".json", out, "JSON"];
Print["wrote kernels_d", dim, ".json"];
