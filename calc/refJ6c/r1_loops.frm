#-
#include ../hdr.txt
* Referee J6c (own code, own rules; Peskin conventions D = d - i A^a T^a, couplings in T).
* Lagrangian: psibar i dslash psi + psibar gb^mu (T_L P_L + T_R P_R) psi A_mu + psibar gh^mu That psi Ahat_mu
* Rules (vertex = i x coefficient in L):
*   fermion vertex  i [ gb^mu (l PL + r PR) + gh^mu h ]   (tags l,r,h = T_L, T_R, That at that position)
*   fermion prop i kslash/(k^2-m^2); boson prop -i[g - (1-x) k k /(k^2-m^2)]/(k^2-m^2); ghost prop i/(k^2-m^2)
*   3-gauge (all in): f^{abc}[g^{mn}(p1-p2)^r + g^{nr}(p2-p3)^m + g^{rm}(p3-p1)^n]  (Peskin 16.10)
*   BF extra (common xi): (1/xi) f^{ebc}[g^{rho ga} kb^be - g^{rho be} kc^ga]   (from -(1/2xi)(Dbar.Q)^2)
*   ghost vertex (cbar^a leg, A^b_mu, c^c): + f^{abc} p_in^mu, p_in = momentum entering through the cbar leg
*   source Rbar (s psi) = Rbar i c^d T_chi^d psi -> vertex -(l PL + r PR)
* BMHV realisation: gb = g_(1,.) (4 dim), gh^mu = g5_(1) g_(2,mu) (nh dims), g5 = g5_(1).
* NDR (vector-like D-dim gammas) = same expressions with all tags l=r=h=1 (BMHV with T_L=T_R=That).
* Output: numerators (after traces and kb tensor reduction) in kb2^a kh2^b dinv^n; integrals done in r2_check.py.
Off Statistics;
Symbols l1,r1,h1,l2,r2,h2,l3,r3,h3,la,ra,xb,xc,nh,kb2,kh2,dinv,lam;
Vectors kb,kh,e,f,p,q;
Indices mu,nu,mu1,mu2,mu3,mu4;
Indices al=nh,be=nh;
Tensor ktens;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define VK1 "(g_(1,kb)*(l1*`PL'+r1*`PR')+g5_(1)*g_(2,kh)*h1)"
#define VK2 "(g_(1,kb)*(l2*`PL'+r2*`PR')+g5_(1)*g_(2,kh)*h2)"
#define VK3 "(g_(1,kb)*(l3*`PL'+r3*`PR')+g5_(1)*g_(2,kh)*h3)"
#define VE1 "(g_(1,e)*(l1*`PL'+r1*`PR'))"
#define VE2 "(g_(1,e)*(l2*`PL'+r2*`PR'))"
#define K2 "(kb.kb+kh.kh)"
* ---- self-energy, fermion momentum p-k (p -> lam p, keep lam^1); positions 2 (out), 1 (in)
L SE = i_*i_*i_*(-i_)*(
   g_(1,mu)*(l2*`PL'+r2*`PR')*(lam*g_(1,p)-`KS')*g_(1,mu)*(l1*`PL'+r1*`PR')
 + g5_(1)*g_(2,al)*h2*(lam*g_(1,p)-`KS')*g5_(1)*g_(2,al)*h1
 - (1-xb)*`VK2'*(lam*g_(1,p)-`KS')*`VK1'*dinv ) * dinv^2*(1+2*lam*kb.p*dinv);
* ---- abelian vertex at zero momenta: boson (xb) from position 1 to position 3; external A at middle (la,ra)
L AB = i_^5*(-i_)*(
   g_(1,mu)*(l3*`PL'+r3*`PR')*(-`KS')*g_(1,e)*(la*`PL'+ra*`PR')*(-`KS')*g_(1,mu)*(l1*`PL'+r1*`PR')
 + g5_(1)*g_(2,al)*h3*(-`KS')*g_(1,e)*(la*`PL'+ra*`PR')*(-`KS')*g5_(1)*g_(2,al)*h1
 - (1-xb)*`VK3'*(-`KS')*g_(1,e)*(la*`PL'+ra*`PR')*(-`KS')*`VK1'*dinv ) * dinv^3;
* ---- triangle at zero momenta: boson b (xb) at position 2, boson c (xc) at position 1; times f^{abc} T^b T^c
*  Value = i f^{abc} [ -uA KS wK + 2 (e.k) UW - uK KS wA ] dinv^3   (conventional)
*  BF (xb=xc=xi): Value = i f^{abc} [ -(1-1/xi)(uA KS wK + uK KS wA) + 2 (e.k) UW ] dinv^3
#define UA "(`VE2'-(1-xb)*`VK2'*kb.e*dinv)"
#define UK "(`VK2'*(1-(1-xb)*`K2'*dinv))"
#define WA "(`VE1'-(1-xc)*`VK1'*kb.e*dinv)"
#define WK "(`VK1'*(1-(1-xc)*`K2'*dinv))"
#define UW "(g_(1,mu)*(l2*`PL'+r2*`PR')*`KS'*g_(1,mu)*(l1*`PL'+r1*`PR') + g5_(1)*g_(2,al)*h2*`KS'*g5_(1)*g_(2,al)*h1 - (2-xb-xc)*`VK2'*`KS'*`VK1'*dinv + (1-xb)*(1-xc)*`VK2'*`KS'*`VK1'*`K2'*dinv^2)"
L TC = i_*( -`UA'*`KS'*`WK' + 2*kb.e*`UW' - `UK'*`KS'*`WA' )*dinv^3;
L TF = i_*( -(1-1/xb)*(`UA'*`KS'*`WK' + `UK'*`KS'*`WA') + 2*kb.e*`UW' )*dinv^3;
* ---- antifield vertex Rbar c^a psi at zero momenta: source at position 2 (T^d), boson b (xb) at position 1
*  Value = f^{dba} T^d KS (V1.k) [1-(1-xb) k^2 dinv] dinv^3
L AF = (l2*`PL'+r2*`PR')*`KS'*`VK1'*(1-(1-xb)*`K2'*dinv)*dinv^3;
* ---- rho-c: Value/(-i C_A) = [k.f - (1-xb)(k.f + lam q.f)(k^2 + lam k.q) dinvP] dinvP dinv, dinvP = dinv(1-2 lam k.q dinv)
L RC = ( kb.f - (1-xb)*(kb.f+lam*q.f)*(`K2'+lam*kb.q)*dinv*(1-2*lam*kb.q*dinv) )*dinv*(1-2*lam*kb.q*dinv)*dinv;
.sort
if (count(lam,1) > 1) discard;
.sort
L seL = SE*g_(1,f)*`PR';
L seR = SE*g_(1,f)*`PL';
L abL = AB*g_(1,f)*`PR';
L abR = AB*g_(1,f)*`PL';
L tcL = TC*g_(1,f)*`PR';
L tcR = TC*g_(1,f)*`PL';
L tfL = TF*g_(1,f)*`PR';
L tfR = TF*g_(1,f)*`PL';
L afL = AF*`PL';
L afR = AF*`PR';
L rc = RC;
.sort
Drop SE,AB,TC,TF,AF,RC;
* make sure every term carries a unit matrix on each line, so that tr(1)=4 is applied uniformly
multiply gi_(1)*gi_(2);
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
* line-2 trace normalisation tr(1)=4, line-1 projections give 2 x coefficient
multiply 1/8;
id kh.kh = kh2;
id kb.kb = kb2;
ToTensor kb,ktens;
id ktens(mu?,nu?,mu1?,mu2?,mu3?,mu4?) = kb2^3*dd_(mu,nu,mu1,mu2,mu3,mu4)/192;
id ktens(mu?,nu?,mu1?,mu2?) = kb2^2*dd_(mu,nu,mu1,mu2)/24;
id ktens(mu?,nu?) = kb2*d_(mu,nu)/4;
id ktens(mu?) = 0;
id ktens(mu?,nu?,mu1?) = 0;
id ktens(mu?,nu?,mu1?,mu2?,mu3?) = 0;
if (count(ktens,1)) exit "unreduced";
.sort
id lam = 1;
.sort
Format 120;
Bracket kb2,kh2,dinv,nh;
Print +s;
.end
