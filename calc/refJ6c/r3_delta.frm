#-
#include ../hdr.txt
* Referee J6c: Delta-inserted diagrams, own derivation of the breaking (rederived in the referee report):
*   s S0 = int c^a [ -psibar gh^mu (T_R-T_L)^a g5 dhat_mu psi ] + (dhat_mu c^a) psibar gh^mu (That^a - T_chi^a) psi + (Ahat terms)
* Insertion rule = i x coefficient, d -> -i p_in:
*   term1: -(gh.phat_in)(T_R-T_L) g5 -> realised as -(r-l) g_(2,phat_in)  (gh g5 = g5 g5 g_(2) = g_(2))
*   term2: (gh.lhat)(That - T_chi), lhat = incoming ghost momentum
* A1: external ghost (momentum q) on term1 inside a boson loop (only alpha diagram for That = 0 at the external a);
* G1, G2: internal ghost from the Delta vertex to the ghost-gauge vertex where the external ghost enters.
* Fermion in p; ghost/alpha q; keep first order in (p,q) via lam.
Off Statistics;
Symbols l1,r1,h1,l2,r2,h2,l3,r3,h3,la,ra,xb,nh,kb2,kh2,dinv,lam;
Vectors kb,kh,f,p,q;
Indices mu,nu,mu1,mu2,mu3,mu4;
Indices al=nh;
Tensor ktens;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define K2 "(kb.kb+kh.kh)"
#define VK1 "(g_(1,kb)*(l1*`PL'+r1*`PR')+g5_(1)*g_(2,kh)*h1)"
#define VQ1 "(g_(1,q)*(l1*`PL'+r1*`PR'))"
#define VK2 "(g_(1,kb)*(l2*`PL'+r2*`PR')+g5_(1)*g_(2,kh)*h2)"
#define VQ2 "(g_(1,q)*(l2*`PL'+r2*`PR'))"
#define DP "dinv*(1-2*lam*kb.q*dinv)"
* Gamma^b_nu D^{nu la}(P) k_la / (-i), P = k + q
#define GD1 "(`DP'*(`VK1' - (1-xb)*(`VK1'+lam*`VQ1')*(`K2'+lam*kb.q)*`DP'))"
#define GD2 "(`DP'*(`VK2' - (1-xb)*(`VK2'+lam*`VQ2')*(`K2'+lam*kb.q)*`DP'))"
* ---- A1: psi(p) -> V1 (emits k) -> S(p-k) -> term1 (phat_in=-khat, absorbs q) -> S(p+q-k) -> V3 (absorbs k)
*   factors: i(V) i(S) [Delta] i(S) i(V) (-i)(D) = -i
L A1 = -i_*(
   g_(1,mu)*(l3*`PL'+r3*`PR')*(lam*(g_(1,p)+g_(1,q))-`KS')*(ra-la)*g_(2,kh)*(lam*g_(1,p)-`KS')*g_(1,mu)*(l1*`PL'+r1*`PR')
 + g5_(1)*g_(2,al)*h3*(lam*(g_(1,p)+g_(1,q))-`KS')*(ra-la)*g_(2,kh)*(lam*g_(1,p)-`KS')*g5_(1)*g_(2,al)*h1
 - (1-xb)*(g_(1,kb)*(l3*`PL'+r3*`PR')+g5_(1)*g_(2,kh)*h3)*(lam*(g_(1,p)+g_(1,q))-`KS')*(ra-la)*g_(2,kh)
        *(lam*g_(1,p)-`KS')*`VK1'*dinv )
   * dinv*(1+2*lam*kb.p*dinv) * dinv*(1+2*lam*(kb.p+kb.q)*dinv) * dinv;
* ---- G1: psi(p) -> V1^b (absorbs P=k+q) -> S(p+k+q) -> Delta^d (term1 phat_in=khat; term2 lhat=-khat) -> out
*   factors: [Delta] i(S) i(V) (-i)(D) i(ghost) = -1 ; ghost vertex f^{dba} k (cbar leg momentum in = k)
L G1 = -1*( -(r2-l2)*g_(2,kh) - g5_(1)*g_(2,kh)*(h2-l2*`PL'-r2*`PR') )
   * (lam*(g_(1,p)+g_(1,q))+`KS')*dinv*(1-2*lam*(kb.p+kb.q)*dinv) * `GD1' * dinv;
* ---- G2: psi(p) -> Delta^d (term2 only: phat_in = 0; lhat = -khat) -> S(p-k) -> V2^b (absorbs P) -> out
L G2 = -1*`GD2'*(lam*g_(1,p)-`KS')*dinv*(1+2*lam*kb.p*dinv)
   * ( - g5_(1)*g_(2,kh)*(h1-l1*`PL'-r1*`PR') ) * dinv;
.sort
if (count(lam,1) != 1) discard;
.sort
L a1L = A1*g_(1,f)*`PR';
L a1R = A1*g_(1,f)*`PL';
L g1L = G1*g_(1,f)*`PR';
L g1R = G1*g_(1,f)*`PL';
L g2L = G2*g_(1,f)*`PR';
L g2R = G2*g_(1,f)*`PL';
.sort
Drop A1,G1,G2;
multiply gi_(1)*gi_(2);
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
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
