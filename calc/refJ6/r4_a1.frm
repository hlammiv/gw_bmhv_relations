#-
#include ../trackM4/form_hdr.txt
* Referee J6: HV same-line photon vertex on gbar^mu P_L :  g^al g^rho gbar^mu P_L g_rho g_al  (al, rho D-dim)
* projected on gbar^mu P_L (cLL) and gbar^mu P_R (cRL). gammahat = g5 (x) Gammahat.
Off Statistics;
Symbols nh,ep;
Indices mu,a1,a2;
Dimension nh;
Indices b1,b2;
Dimension 4;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
L chain = (g_(1,a1)*g_(1,a2) *g_(1,mu)*`PL'* g_(1,a2)*g_(1,a1)
        + g_(1,a1)*g5_(1)*g_(2,b2) *g_(1,mu)*`PL'* g5_(1)*g_(2,b2)*g_(1,a1)
        + g5_(1)*g_(2,b1)*g_(1,a2) *g_(1,mu)*`PL'* g_(1,a2)*g5_(1)*g_(2,b1)
        + g5_(1)*g_(2,b1)*g5_(1)*g_(2,b2) *g_(1,mu)*`PL'* g5_(1)*g_(2,b2)*g5_(1)*g_(2,b1));
.sort
L cLL = chain*gi_(2)*g_(1,mu)*`PR'/8/4;
L cRL = chain*gi_(2)*g_(1,mu)*`PL'/8/4;
.sort
Drop chain;
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
id nh = -2*ep;
Print +s;
.end
