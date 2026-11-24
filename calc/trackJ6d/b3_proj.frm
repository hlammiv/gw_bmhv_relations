#-
#include ../trackM4/form_hdr.txt
* Track J6d: which evanescent conventions the projection of b1_box.frm implements.
* (i) HV: sum_{a,b} ghat^a ghat^b G (x) ghat_a ghat_b G' = tau n G (x) G' + evanescent (Track K, calc/trackK/kengine.py),
*     G = G' = gammabar^mu P_L;  expected tau = 1 for the line-by-line normalised hat trace.
* (ii) NDR (D-dim gammas, P_L appended at the right end, as in b1_box.frm):
*     g^al g^rho g^be P_L (x) g_be g_rho g_al P_L = 4 [1 + a (4 - d)] g^rho P_L (x) g_rho P_L + E(a)
*     (Cirigliano et al. 2306.03138; calc/trackJ6/a4_left.py), 4 - d = -nh;  and the uncrossed
*     g^al g^rho g^be P_L (x) g_al g_rho g_be P_L = 16 [1 + c (4 - d)] g^rho P_L (x) g_rho P_L + ...
* Projection exactly as in b1_box.frm: tr1[A gb_lam P_R] tr3[B gb^lam P_R]/16, hat traces normalised to 1.
Off Statistics;
Symbols nh;
Indices mu,lam,i1,i2,i3;
Dimension nh;
Indices a1,a2,a3,al,be;
Dimension 4;
#define PL1 "(g7_(1)/2)"
#define PR1 "(g6_(1)/2)"
#define PL3 "(g7_(3)/2)"
#define PR3 "(g6_(3)/2)"
* slot k: bar part g_(line,ik), hat part g5_(line)*g_(line+1,ak)
#define bA "g_(1,i1)"
#define hA "g5_(1)*g_(2,a1)"
#define bR "g_(1,i2)"
#define hR "g5_(1)*g_(2,a2)"
#define bB "g_(1,i3)"
#define hB "g5_(1)*g_(2,a3)"
#define cbA "g_(3,i1)"
#define chA "g5_(3)*g_(4,a1)"
#define cbR "g_(3,i2)"
#define chR "g5_(3)*g_(4,a2)"
#define cbB "g_(3,i3)"
#define chB "g5_(3)*g_(4,a3)"
L HV = g5_(1)*g_(2,al)*g5_(1)*g_(2,be)*g_(1,mu)*`PL1' * g5_(3)*g_(4,al)*g5_(3)*g_(4,be)*g_(3,mu)*`PL3';
L NDRc = 0
#do A={b,h}
#do R={b,h}
#do B={b,h}
 + ``A'A'*``R'R'*``B'B'*`PL1' * `c`B'B'*`c`R'R'*`c`A'A'*`PL3'
#enddo
#enddo
#enddo
 ;
L NDRu = 0
#do A={b,h}
#do R={b,h}
#do B={b,h}
 + ``A'A'*``R'R'*``B'B'*`PL1' * `c`A'A'*`c`R'R'*`c`B'B'*`PL3'
#enddo
#enddo
#enddo
 ;
.sort
L pHV = HV*g_(1,lam)*`PR1'*g_(3,lam)*`PR3'/16;
L pNDRc = NDRc*g_(1,lam)*`PR1'*g_(3,lam)*`PR3'/16;
L pNDRu = NDRu*g_(1,lam)*`PR1'*g_(3,lam)*`PR3'/16;
.sort
Drop HV,NDRc,NDRu;
multiply gi_(2)*gi_(4)/16;
trace4,1;
trace4,3;
.sort
contract;
.sort
Dimension nh;
tracen,2;
tracen,4;
.sort
Dimension 4;
Print +s;
.end
