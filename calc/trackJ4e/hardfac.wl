(* Track J4e: hard factors of the leading soft regions of the rainbow groups with the site on the inner line
   (R_i s2: inner photon dressed by Pi_R; R_o s2 and the two-loop Rb s2: inner photon bare), computed from scratch
   in closed form (no code of calc/trackJ4d used).
   Hard subgraph at zero soft momenta: [i gbar_b] site(q) [i gbar_a] D^{ab}(q) times the loop factor i, with
     site = -i qhat^2 gbar^mu/(q^2)^2, qhat^2 = -s (rule: fixed hat mode),  D = A gbar + B qbar qbar.
   gbar_b gbar^mu gbar_a gbar^{ab} = -2 gbar^mu;  qbar-slash gbar^mu qbar-slash -> -(1/2) qbar^2 gbar^mu (4D angular average).
   So H^mu = h(s) gbar^mu,  h = Int d^4qbar/(i pi^2) [ s W / D^2 ],  W = -2A - (1/2) Kb2 B,  D = -q^2 = s + Q,
   Euclidean outer variable Q = qbar_E^2 (Int d^4qbar/(i pi^2) -> Int_0^oo dQ Q),  Kb2 = qbar^2 (Minkowski) = -Q.
   Photon: a gbar + b qbar qbar, a = i/D, b = i(1-xi)/D^2.  Dressed: D Pi_R D with
     i Pi_R = xT (gbar Kb2 - Kbar Kbar) + xg gbar,  (Kbar Kbar).(gbar Kb2 - Kbar Kbar) = 0, so
     A = a^2 (xT Kb2 + xg),  B = -a^2 xT + xg (2 a b + b^2 Kb2),
     xT = -i ex (2-2ep)/(ep(3-2ep)) + 2i/(3ep),
     xg = -i ex (Kb2/(3-2ep) + Kh2/(ep(3-2ep))) + i Kh2/(3ep) + i Kb2/3,   Kh2 = -s,
     ex = ep G11 (s+Q)^-ep,  G11 = e^{ep gE} Gamma(ep)Gamma(1-ep)^2/Gamma(2-2ep)   (the bubble, fpipe.py docstring).
   h = h0 + h1 s^-ep;  the hat-mode lemma gives H_eff = e^{ep gE}/Gamma(1-ep) (-h0 - h1/2) (weights 1, 1/2).
   x-normalisation: x = H/i for a vertex H gbar^mu (P1 = tr[gbar_mu ...]/(16 i)).  *)

G11 = Exp[EulerGamma ep] Gamma[ep] Gamma[1 - ep]^2/Gamma[2 - 2 ep];
qint[al_, be_] := Gamma[1 + al] Gamma[be - al - 1]/Gamma[be];   (* Int_0^oo dQ Q^al (1+Q)^-be at s = 1 *)
Kb2 = -Q; Kh2 = -1; s = 1; DD = dd;   (* dd stands for 1 + Q *)
a = I/DD; b = I (1 - xi)/DD^2;
W[AA_, BB_] := -2 AA - (1/2) Kb2 BB;

(* integrate s Q W/D^2 dQ; terms carry (1+Q)^(-n - w ep) with w = 0 (no bubble) or 1 (ex) *)
hcoef[expr_] := Module[{parts, out = {0, 0}},
  (* expr is a polynomial in Q times powers of DD and EXX = (1+Q)^-ep *)
  parts = If[Head[Expand[expr]] === Plus, List @@ Expand[expr], {Expand[expr]}];
  Do[Module[{w = Exponent[t, EXX], al, be, c},
     c = t /. EXX -> 1;
     al = Exponent[c /. dd -> 1, Q]; be = -Exponent[c /. Q -> 1, dd];
     out[[w + 1]] += (c /. {Q -> 1, dd -> 1}) qint[al, be + w ep]], {t, parts}];
  out];

bare = s Q W[a, b]/DD^2;
xT = -I EXX ep G11 (2 - 2 ep)/(ep (3 - 2 ep)) + 2 I/(3 ep);
xg = -I EXX ep G11 (Kb2/(3 - 2 ep) + Kh2/(ep (3 - 2 ep))) + I Kh2/(3 ep) + I Kb2/3;
AA = a^2 (xT Kb2 + xg); BB = -a^2 xT + xg (2 a b + b^2 Kb2);
dressed = s Q W[AA, BB]/DD^2;

ser[x_, n_] := Normal[Series[x, {ep, 0, n}]];
hb = hcoef[Expand[bare]];
Print["bare hard factor: h0 = ", Simplify[hb[[1]]], " ; h1 = ", hb[[2]]];
x1 = Simplify[ser[Exp[EulerGamma ep]/Gamma[1 - ep] (-hb[[1]])/I, 3]];
Print["bare: H_eff/i = e^{ep gE}/Gamma(1-ep)(-h0)/i = ", Collect[x1, ep, Factor]];
Print["   its ep^0 part minus (5+xi)/6 = ", Simplify[Coefficient[x1, ep, 0] - (5 + xi)/6]];

hd = hcoef[Expand[dressed]];
hd = Simplify /@ hd;
Heff = ser[Exp[EulerGamma ep]/Gamma[1 - ep] (-hd[[1]] - hd[[2]]/2), 2];
Heff = Collect[Expand[Heff /. Pi -> Sqrt[6 zeta2]], ep, Factor];
Print["dressed: h0 = ", Collect[ser[hd[[1]], 1], ep, Factor]];
Print["dressed: h1 = ", Collect[Expand[ser[hd[[2]], 1] /. Pi -> Sqrt[6 zeta2]], ep, Factor]];
Print["dressed: H_eff = ", Heff];
X2 = (153 + 4 xi + 3 xi^2)/(720 ep) + (1221 - 92 xi + 471 xi^2)/43200;
Print["   [H_eff]_{ep<=0}/i - x^(2)[Y^2 TrY^2] (Paper II) = ", Simplify[(Coefficient[Heff, ep, -1]/ep + Coefficient[Heff, ep, 0])/I - X2]];
H1 = Coefficient[Heff, ep, 1];
Print["   H1 = [H_eff]_{ep^1} = ", Factor[H1], " ;  at xi = 1: ", Simplify[H1 /. xi -> 1]];
Print["RESULT H1 ", InputForm[Factor[H1]]];
Print["RESULT Heff ", InputForm[Heff]];
Print["RESULT HeffBare ", InputForm[x1]];
py[e_] := StringReplace[ToString[InputForm[Expand[e]]], {"^" -> "**", "zeta2" -> "z2"}];
Print["PY Heff1 = ", py[Normal[Series[Heff, {ep, 0, 1}]]]];
Print["PY HeffBare1 = ", py[I Normal[Series[x1, {ep, 0, 2}]] /. Pi -> Sqrt[6 zeta2]]];
