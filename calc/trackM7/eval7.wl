(* Track M7: integrals and assembly for the non-abelian gamma5-odd three-gauge-boson function at (p,-p,0).
   Input: fw/terms.m from gen7.py (FORM numerators, colour coefficients).  Integrals: Track M engine
   (calc/trackM/m_engine.wl, loaded unchanged): O(N) averages of the bar-space invariants, massless two-loop
   propagator integrals F(a1..a5) on the lines D1=-k^2, D2=-(k+p)^2, D3=-l^2, D4=-(l+p)^2, D5=-(k-l)^2.
   Normalization: one constant, fixed by the one-loop triangle k1 = 4/3 (eps^0).  Everything else is output. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "trackM", "m_engine.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "fw", "terms.m"}]];
t0 = AbsoluteTime[];
conv[num_] := Module[{e = Expand[num /. {KBB -> kp^2/pp - aq, KBLB -> kp lp/pp - bq, LBLB -> lp^2/pp - cq, dim -> d}], r},
   r = CoefficientRules[e, {aq, bq, cq}];
   Expand[Total[(#[[2]] avg @@ #[[1]]) & /@ r] /. toInv /. NN -> d - 1]];
val[cls_, base_, num_] := Module[{e = conv[num], r},
   If[e === 0, Return[0]];
   r = CoefficientRules[e, {X1, X2, X3, X4, X5}];
   If[cls == 0,
    If[base[[3 ;; 5]] =!= {0, 0, 0}, Print["one-loop base error"]; Abort[]];
    Total[(int1[#[[2]], base[[1 ;; 2]] + #[[1, 1 ;; 2]]]) & /@ r],
    Total[(int2[#[[2]], base + #[[1]]]) & /@ r]]];
res = <||>;
Do[Module[{cls = t[[1]], lab = t[[2]], v},
   v = val[cls, t[[7]], t[[8]]];
   res[lab] = {cls, t[[3]], t[[4]], t[[5]], t[[6]], v}], {t, terms7}];
Print["integrals done, ", Round[AbsoluteTime[] - t0], " s"];
sel[c_] := Select[Values[res], #[[1]] == c &];
O1 = Total[Function[l, res[l][[5]] res[l][[6]]] /@ Select[Keys[res], StringStartsQ[#, "t_"] &]];
KIN = Total[Function[l, res[l][[5]] res[l][[6]]] /@ Select[Keys[res], StringStartsQ[#, "kin_"] &]];
K1 = fin1[O1];
norm = (4/3)/(K1 /. eps -> 0);
Print["one loop triangle k1 (normalized), to O(eps): ", cl[norm fin1[O1, 1]]];
Print["kinetic insertions, unit coefficient, to O(eps): ", cl[norm fin1[KIN, 1]]];
two[c_, w_] := Total[Function[l, res[l][[w]] res[l][[5]] res[l][[6]]] /@ Select[Keys[res], res[#][[1]] == c &]];
row[x_] := Module[{y = norm fin2[x]}, Collect[Expand[y /. om -> 1 - xi], {eps, Lp, xi}, Simplify]];
rowparts[x_] := Module[{y = Expand[norm fin2[x]]}, Table[Collect[Coefficient[y, om, j], {eps, Lp}, Simplify], {j, 0, 3}]];
Do[Print["class ", c, " C2 part  (om^0..om^3, om = 1-xi): ", rowparts[two[c, 2]]];
   Print["class ", c, " CA part  (om^0..om^3): ", rowparts[two[c, 3]]];
   Print["class ", c, " f part (rep 3, must vanish): ", rowparts[two[c, 4]]], {c, 1, 4}];
(* counterterms (2004.14398 Eqs. SingularCT1Loop_NoScalarContrib, FiniteCT1Loop), units g^2/16pi^2:
   vertex  c' = -(xi C2 + (3+xi)/4 CA)/eps ;  kinetic  c = -xi C2/eps + (5+xi)/6 C2 *)
sctC2 = norm fin1[(-xi/eps) (3 O1 + KIN)];
fctC2 = norm fin1[((5 + xi)/6) KIN];
sctCA = norm fin1[(-(3 + xi)/(4 eps)) 3 O1];
clean[x_] := Collect[Expand[x], {eps, Lp, xi}, Simplify];
Print["C2: singular c.t. ", clean[sctC2], "   finite c.t. ", clean[fctC2]];
Print["CA: singular vertex c.t. -(3+xi)/(4 eps) x 3 vertices: ", clean[sctCA]];
totC2 = clean[Sum[row[two[c, 2]], {c, 1, 4}] + sctC2 + fctC2];
totCA = clean[Sum[row[two[c, 3]], {c, 1, 4}] + sctCA];
Print["TOTAL C2 dtil (abelian TrY^5 analogue): ", totC2];
Print["TOTAL CA dtil: ", totCA];
Print["  CA diagrams only (classes 1-4): ", clean[Sum[row[two[c, 3]], {c, 1, 4}]]];
Print["  CA class 1+2 + vertex c.t.: ", clean[row[two[1, 3]] + row[two[2, 3]] + sctCA]];
Print["  CA class 3+4: ", clean[row[two[3, 3]] + row[two[4, 3]]]];
Print["time ", Round[AbsoluteTime[] - t0], " s"];
