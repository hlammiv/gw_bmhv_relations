#-
#include ../trackM4/form_hdr.txt
* Track J6d: fermion-loop W self-energy Pi^{mu nu}(p), BMHV and NDR, one left-handed doublet, to O(p^2).
* W vertex: BMHV gammabar^mu P_L (That^W = 0), NDR gamma^mu P_L; external indices mu, nu four-dimensional.
* Loop: tr[ V^mu (K + m1) V^nu (K + pslash + m2) ] d1 d2,  d1 = 1/(k^2-m1^2),
*   d2 = 1/((k+p)^2-m2^2) expanded to O(p^2) around 1/(k^2-m2^2) (symbol e2).
* The mass terms in the numerator drop out of the LL loop in both schemes (P_L m gammabar P_L = 0); they are
* kept to show it.  Realisation as calc/trackJ6b/c1_vertex.frm (gammahat = g5_(1) (x) g_(2,.)).
* NDR: the D-dimensional string without gamma5, times 1/2 (the gamma5 trace gives eps^{mu nu k p} and integrates to 0).
* Output: terms kb2^n1 kh2^n2 d1^a e2^b x tensor structures; integration in w2_self.py.
Off Statistics;
Symbols nh,m1,m2,d1,e2,kb2,kh2,ord;
Vectors p,kb,kh;
Indices mu,nu,i1,i2,i3,i4,i5,i6;
Dimension nh;
Indices al;
Dimension 4;
Tensor ktens;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
* d2 expansion: 1/((k+p)^2 - m2^2) = e2 - e2^2 (2 k.p + p^2) + e2^3 (2 k.p)^2 + O(p^3)
#define D2 "(e2 - e2^2*(2*kb.p + p.p) + e2^3*4*kb.p*kb.p)"
L PiB = g_(1,mu)*`PL'*(`KS'+m1)*g_(1,nu)*`PL'*(`KS'+g_(1,p)+m2) * d1 * `D2';
L PiN = 1/2*g_(1,mu)*`KS'*g_(1,nu)*(`KS'+g_(1,p)) * d1 * `D2';
.sort
multiply gi_(2);
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
multiply 1/4;
id kh.kh = kh2;
id kb.kh = 0;
ToTensor kb,ktens;
id ktens(i1?,i2?,i3?,i4?,i5?,i6?) = kb2^3*dd_(i1,i2,i3,i4,i5,i6)/192;
id ktens(i1?,i2?,i3?,i4?) = kb2^2*dd_(i1,i2,i3,i4)/24;
id ktens(i1?,i2?) = kb2*d_(i1,i2)/4;
id ktens(i1?) = 0;
id ktens(i1?,i2?,i3?) = 0;
id ktens(i1?,i2?,i3?,i4?,i5?) = 0;
.sort
* count powers of p: keep orders 0 and 2 separately
id p(mu) = ord*p(mu);
id p(nu) = ord*p(nu);
id p.p = ord^2*p.p;
if (count(e_,1)) exit "epsilon tensor left";
Bracket ord;
.sort
L PiB0 = PiB[1];
L PiN0 = PiN[1];
L PiB2 = PiB[ord^2];
L PiN2 = PiN[ord^2];
.sort
Drop PiB,PiN;
Format 120;
#write <w1_self.txt> "PiB0 = %E;", PiB0
#write <w1_self.txt> "PiN0 = %E;", PiN0
#write <w1_self.txt> "PiB2 = %E;", PiB2
#write <w1_self.txt> "PiN2 = %E;", PiN2
Bracket d1,e2,kb2,kh2;
Print +s;
.end
