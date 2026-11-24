(* Referee: one-loop fermion self-energy in general xi, BMHV vs NDR, to get z1(xi) and test the composition against an
   independent literature number: 2208.09006 eq:2loopRGE gives gamma_psi^(2) = -a^2 (2/9 TrY^2 Y^2 + 3/2 Y^4) in renormalised BMHV,
   NDR/QED (chiral loop) has -a^2 (TrY^2 Y^2 + 3/2 Y^4).  If Gamma_B = (1+z) Gamma_N then
   gamma_B - gamma_N = (1/2)(beta_e e d/de + beta_xi d/dxi) z = (2/3) a^2 Y^2 TrY^2 (z1 - xi dz1/dxi)   [beta_e=(2/3)a TrY^2, mu dxi/dmu=-2 gamma_A xi]. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "ref_engine.wl"}]];
Q = sl[kf + pf]; PS = sl[pf]; Km = sl[kf]; tr[ms__] := Tr[Dot[ms]];
sOf[x_] := -toInvariants[x]/2;
sg = -int1[sOf[Sum[eta[[r]] tr[PS, gm[[r]], Q, gm[[r]], PR], {r, 4}]], {1, 1}];
sx = -int1[sOf[tr[PS, Km, Q, Km, PR]], {2, 1}];
sB = cl[fin1[sg + (1 - xi) sx]];
(* NDR: d-dim *)
r = ix[1]; sN0[l_] := toG[ctr[trD[Join[{Pq}, l]]]]/(4 pp);
sNg = -int1[sN0[{r, KPq, r}], {1, 1}]; sNx = -int1[sN0[{Kq, KPq, Kq}], {2, 1}];
sN = cl[fin1[sNg + (1 - xi) sNx]];
Print["one-loop s_B(xi) = ", sB, "     s_N(xi) = ", sN];
z1 = Simplify[(sB + xi (-1/eps) + (5 + xi)/6) - (sN - xi/eps)];
Print["z1(xi) = s_B^R - s_N^R = ", z1, "     z1 - xi z1' = ", Simplify[z1 - xi D[z1, xi]]];
Print["predicted gamma_B - gamma_N = (2/3)(z1 - xi z1') a^2 Y^2 TrY^2 = ", Simplify[(2/3) (z1 - xi D[z1, xi])], "     literature: (1 - 2/9) = 7/9"];
