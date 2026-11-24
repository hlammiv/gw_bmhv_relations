#-
#include ../trackM4/form_hdr.txt
* Track J6c: conventional (linear R_xi) gauge, BRST / Slavnov-Taylor level, one loop, fermion sector.
* Own Minkowski Feynman rules (explicit factors of i), same BMHV realisation as calc/trackJ6b/c1_vertex.frm:
*   gammabar = line-1 gammas (4-dim), gammahat^mu = g5_(1) (x) g_(2,mu) (nh = D-4 dims), gamma5 = g5_(1).
* Lagrangian (couplings absorbed):  psibar i dslash psi + psibar gb^mu T_chi^a psi A^a_mu + psibar gh^mu That^a psi Ahat^a_mu
*   T_chi = T_L P_L + T_R P_R;  s psi = i c^a T_chi^a psi;  s A^c = d c^c + f^{cba} A^b c^a  (E16 conventions)
*   L_gh = -cbar^c d^mu (s A^c_mu)  ->  ghost propagator i/k^2, vertex (cbar^c, A^b_mu, c^a): p_cbar^mu f^{cba}
*   antifield term Rbar (s psi) -> vertex  i*(i T_chi^d) = -T_chi^d ;   boson propagator -i[g-(1-x)kk/k^2]/k^2
* BRST breaking with D-dimensional ghost (derived in the note):
*   Delta = c^a [ -psibar gh^mu (T_R-T_L)^a g5 dhat_mu psi ] + (dhat_mu c^a) psibar gh^mu (That^a - T_chi^a) psi
*         + i c^a Ahat^f_mu psibar gh^mu (W_L^{af} P_L + W_R^{af} P_R) psi        (W as in trackJ6_electroweak.tex)
*   Vertex rules (i x coefficient, d -> -i p_incoming):
*     term1: -(r-l) g_(2,phat_in)      term2: g5_(1) g_(2,lhat) (h - l P_L - r P_R)   (lhat: incoming ghost momentum)
*     term3: - g5_(1) g_(2,mu) (wL P_L + wR P_R),  mu evanescent, contracted with the Ahat^f leg
* Every diagram value equals i x (coefficient in the effective action); the loop integral is i/(16 pi^2) x J with
* J the normalisation of c1_vertex.frm (identical I(n1,n2,n3) table).  Results below are Value/(i/(16 pi^2)) unless noted.
* Tags: index 2 = vertex next to the outgoing fermion (left), index 1 = next to the incoming fermion (right);
*   la, ra = T_L^a, T_R^a of the external direction a in the alpha diagram; wL2,wR2 / wL1,wR1 = W^{af} at position 2 / 1.
* External momenta: fermion in p, external ghost/alpha in q (4-dim); ord counts powers of p,q (first order kept).
Off Statistics;
Symbols ep,xb,nh,l1,r1,h1,l2,r2,h2,la,ra,wL1,wR1,wL2,wR2,dinv,kh2,kb2,Gam,ord,n1,n2,n3,L0,PP,QQ;
Vectors p,q,kb,kh;
Indices mu,nu,rho,si;
Dimension nh;
Indices al,be;
Dimension 4;
Tensor ktens;
CFunction I;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define KH "(g5_(1)*g_(2,kh))"
#define GK1 "(g_(1,kb)*(l1*`PL'+r1*`PR')+`KH'*h1)"
#define GK2 "(g_(1,kb)*(l2*`PL'+r2*`PR')+`KH'*h2)"
#define GQ1 "(g_(1,q)*(l1*`PL'+r1*`PR'))"
#define GQ2 "(g_(1,q)*(l2*`PL'+r2*`PR'))"
* -------- (0) convention check: self-energy, Value = i sigma pslash; fermion momentum p-k, boson k
L SEB = i_*i_*i_*(-i_) * (
        ( g_(1,mu)*(l2*`PL'+r2*`PR') * (-`KS'+ord*g_(1,p)) * g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2 * (-`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1 )
        - (1-xb)*`GK2'*(-`KS'+ord*g_(1,p))*`GK1'*dinv ) * dinv^2*(1+ord*2*kb.p*dinv);
L SEN = i_*i_*i_*(-i_) * (
        ( g_(1,mu)*(-`KS'+ord*g_(1,p))*g_(1,mu) + g5_(1)*g_(2,al)*(-`KS'+ord*g_(1,p))*g5_(1)*g_(2,al) )
        - (1-xb)*`KS'*(-`KS'+ord*g_(1,p))*`KS'*dinv ) * dinv^2*(1+ord*2*kb.p*dinv);
* -------- (1) antifield vertex Rbar c^a psi at zero momenta: ghost d (left, at Rbar), boson b (right).
*   Value = f^{dba} x [ (-T_chi^d) (i KS dinv) (i Gamma^b_nu) (-i D^{nu mu}(k) dinv) (k_mu) (i dinv) ],  D.k = xb k
L AFB = (-1)*i_*i_*(-i_)*i_ * xb * (l2*`PL'+r2*`PR') * `KS' * `GK1' * dinv^3;
L AFN = (-1)*i_*i_*(-i_)*i_ * xb * `KS' * `KS' * dinv^3;
* -------- (2) alpha (external c^a on the Delta vertex) diagrams
*   A1: psi(p) -> Gamma^b_nu (emits k) -> S(p-k) -> term1 (+q; phat_in = -khat) -> S(p+q-k) -> Gamma^b_mu -> out
L A1 = i_*i_*i_*i_*(-i_) * (
        ( g_(1,mu)*(l2*`PL'+r2*`PR') * (-`KS'+ord*(g_(1,p)+g_(1,q))) * (ra-la)*g_(2,kh)
          * (-`KS'+ord*g_(1,p)) * g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2 * (-`KS'+ord*(g_(1,p)+g_(1,q))) * (ra-la)*g_(2,kh)
          * (-`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1 )
        - (1-xb)*`GK2'*(-`KS'+ord*(g_(1,p)+g_(1,q)))*(ra-la)*g_(2,kh)*(-`KS'+ord*g_(1,p))*`GK1'*dinv )
        * dinv^3*(1+ord*2*kb.p*dinv)*(1+ord*2*(kb.p+kb.q)*dinv);
*   A2: psi(p) -> Gamma^f_nu (emits k) -> S(p-k) -> term3 (absorbs Ahat^f and alpha) -> out ; W tags at position 2
L A2 = i_*i_*(-i_) * (
        -g5_(1)*g_(2,al)*(wL2*`PL'+wR2*`PR') * (-`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1
        + (1-xb)*g5_(1)*g_(2,kh)*(wL2*`PL'+wR2*`PR') * (-`KS'+ord*g_(1,p)) * `GK1'*dinv )
        * dinv^2*(1+ord*2*kb.p*dinv);
*   A3: psi(p) -> term3 (emits Ahat^f, absorbs alpha) -> S(p+q-k) -> Gamma^f_mu -> out ; W tags at position 1
L A3 = i_*i_*(-i_) * (
        -g5_(1)*g_(2,al)*h2 * (-`KS'+ord*(g_(1,p)+g_(1,q))) * g5_(1)*g_(2,al)*(wL1*`PL'+wR1*`PR')
        + (1-xb)*`GK2' * (-`KS'+ord*(g_(1,p)+g_(1,q))) * g5_(1)*g_(2,kh)*(wL1*`PL'+wR1*`PR')*dinv )
        * dinv^2*(1+ord*2*(kb.p+kb.q)*dinv);
* -------- (3) ghost-internal diagrams (external ghost c^a at the ghost vertex; internal ghost d from Delta), / f^{dba}
*   ghost momentum k from the Delta vertex to the ghost vertex; boson P = k+q from the ghost vertex to Gamma^b.
*   D^{nu mu}(P) k_mu Gamma^b_nu = Gamma.k - (1-xb) (Gamma.P)(P.k) dinvP ,  dinvP = dinv(1-ord 2 kb.q dinv)
*   G1: psi(p) -> Gamma^b (absorbs P) -> S(p+k+q) -> Delta^d (term1 phat_in = khat, term2 lhat = -khat) -> out
L G1 = i_*i_*(-i_)*i_ * (
        -(r2-l2)*g_(2,kh) - g5_(1)*g_(2,kh)*(h2-l2*`PL'-r2*`PR') )
        * (`KS'+ord*(g_(1,p)+g_(1,q))) * dinv*(1-ord*2*(kb.p+kb.q)*dinv)
        * ( `GK1' - (1-xb)*(`GK1'+ord*`GQ1')*(kb.kb+kh.kh+ord*kb.q)*dinv*(1-ord*2*kb.q*dinv) )
        * dinv*(1-ord*2*kb.q*dinv) * dinv;
*   G2: psi(p) -> Delta^d (term2 only, lhat = -khat; term1 has phat_in = phat = 0) -> S(p-k) -> Gamma^b (absorbs P) -> out
L G2 = i_*i_*(-i_)*i_ *
        ( `GK2' - (1-xb)*(`GK2'+ord*`GQ2')*(kb.kb+kh.kh+ord*kb.q)*dinv*(1-ord*2*kb.q*dinv) )
        * (-`KS'+ord*g_(1,p)) * dinv*(1+ord*2*kb.p*dinv)
        * ( - g5_(1)*g_(2,kh)*(h1-l1*`PL'-r1*`PR') )
        * dinv*(1-ord*2*kb.q*dinv) * dinv;
* -------- (4) rho-c two-point function (bosonic; BMHV = NDR), Value = q_rho z ;  divided by f^{cbe} f^{eba}
*   Value = (i f^{cbe} g_{rho nu}) (-i D^{nu la}(P) dinvP) (k_la f^{eba}) (i dinv), boson P = k+q into the rho vertex
L RHO = i_*(-i_)*i_ * ( kb(rho) - (1-xb)*(kb(rho)+ord*q(rho))*(kb.kb+kh.kh+ord*kb.q)*dinv*(1-ord*2*kb.q*dinv) )
        * dinv*(1-ord*2*kb.q*dinv) * dinv;
.sort
if (count(ord,1) > 1) discard;
.sort
* projections: L component (Tr[ . gb^rho P_R]/2), R component (Tr[ . gb^rho P_L]/2); AF: Tr[ . P_X]/2
L seBL = SEB*g_(1,rho)*`PR'/2;
L seBR = SEB*g_(1,rho)*`PL'/2;
L seN  = SEN*g_(1,rho)/4;
L afBL = AFB*`PL'/2;
L afBR = AFB*`PR'/2;
L afN  = AFN/4;
L a1L = A1*g_(1,rho)*`PR'/2;
L a1R = A1*g_(1,rho)*`PL'/2;
L a2L = A2*g_(1,rho)*`PR'/2;
L a2R = A2*g_(1,rho)*`PL'/2;
L a3L = A3*g_(1,rho)*`PR'/2;
L a3R = A3*g_(1,rho)*`PL'/2;
L g1L = G1*g_(1,rho)*`PR'/2;
L g1R = G1*g_(1,rho)*`PL'/2;
L g2L = G2*g_(1,rho)*`PR'/2;
L g2R = G2*g_(1,rho)*`PL'/2;
L rh = RHO;
.sort
Drop SEB,SEN,AFB,AFN,A1,A2,A3,G1,G2,RHO;
multiply gi_(2);
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
id kh.kh = kh2;
multiply 1/4;
ToTensor kb,ktens;
id ktens(mu?,nu?,rho?,al?,be?,si?) = kb2^3*dd_(mu,nu,rho,al,be,si)/192;
id ktens(mu?,nu?,rho?,al?) = kb2^2*dd_(mu,nu,rho,al)/24;
id ktens(mu?,nu?) = kb2*d_(mu,nu)/4;
id ktens(mu?) = 0;
id ktens(mu?,nu?,rho?) = 0;
id ktens(mu?,nu?,rho?,al?,be?) = 0;
if (count(ktens,1)) exit "unreduced tensor";
.sort
id ord = 1;
multiply I(0,0,0);
repeat id kb2*I(n1?,n2?,n3?) = I(n1+1,n2,n3);
repeat id kh2*I(n1?,n2?,n3?) = I(n1,n2+1,n3);
repeat id dinv*I(n1?,n2?,n3?) = I(n1,n2,n3+1);
* only log-divergent integrals can survive (dimension counting); delta_ keeps n3 = n1+n2+2
id I(n1?,n2?,n3?) = I(n1,n2)*delta_(n1+n2+2-n3);
id I(n1?,0) = fac_(n1+1)*invfac_(n1+1)*Gam;
id I(n1?,1) = fac_(n1+1)*(nh/2)*invfac_(n1+2)*Gam;
id I(n1?,2) = fac_(n1+1)*(nh/2)*(nh/2+1)*invfac_(n1+3)*Gam;
id I(n1?,3) = fac_(n1+1)*(nh/2)*(nh/2+1)*(nh/2+2)*invfac_(n1+4)*Gam;
if (count(I,1)) exit "unreduced integral";
id nh = -2*ep;
id Gam = 1/ep + L0;
.sort
if (count(ep,1) > 0) discard;
id p(rho) = PP;
id q(rho) = QQ;
.sort
* BMHV - NDR for the two-point function and the antifield vertex
L dseL = seBL - l2*l1*seN;
L dseR = seBR - r2*r1*seN;
L dafL = afBL - l2*l1*afN;
L dafR = afBR - r2*r1*afN;
.sort
On Statistics;
Format 150;
Bracket ep,L0,PP,QQ;
Print +s seN,afN,dseL,dseR,dafL,dafR,a1L,a1R,a2L,a2R,a3L,a3R,g1L,g1R,g2L,g2R,rh;
.end
