#-
#include ../trackM4/form_hdr.txt
* Track J6d: one-loop W-N box (N = photon or Z) for a charged-current four-fermion amplitude at zero external
* momenta, massless external fermions, BMHV and NDR integrands, Dirac algebra exact in D = 4 + nh.
*
* Lines: line 1 = fbar_1 ... f_2  (beta decay: ubar ... d;  muon decay: nu_mubar ... mu)
*        line 2 = fbar_3 ... f_4  (beta decay: ebar ... v_nu; muon decay: ebar ... v_nu_e)
* W (momentum k) runs from line 1 to line 2, N carries -k.  Fermion propagators i kslash/k^2.
*   D13: line1 = N(f1) S(-k) W ,  line2 = N(f3) S(k) W     sign -1
*   D23: line1 = W S(k) N(f2)  ,  line2 = N(f3) S(k) W     sign +1
*   D14: line1 = N(f1) S(-k) W ,  line2 = W S(-k) N(f4)    sign +1
*   D24: line1 = W S(k) N(f2)  ,  line2 = W S(-k) N(f4)    sign -1
* BMHV vertices: W: gammabar^mu P_L (That^W = 0);  N on fermion f: gammabar^a (lf P_L + rf P_R) + gammahat^a hf.
* NDR vertices: W: gamma^mu P_L;  N: gamma^a (lf P_L + rf P_R); all chirality moved to the right end (only lf survives).
* Propagators: W: [g - (1-xW) k k dWx] dW ,  N: [g - (1-xN) k k dNx] dN  with dW = 1/(k^2-MW^2),
*   dWx = 1/(k^2-xW MW^2), dN = 1/(k^2-MN^2), dNx = 1/(k^2-xN MN^2), dk = 1/k^2.  Overall i-factors: i^4 i^2 (-i)^2 = 1.
* Realisation (as calc/trackJ6b/c1_vertex.frm): gammabar = spin line 1 (resp. 3) in 4 dims,
*   gammahat^al = g5_(1) (x) g_(2,al)  (resp. g5_(3) (x) g_(4,al)),  al in nh = D-4 dims; k = kb + kh.
* Projection onto  gammabar^lam P_X (x) gammabar_lam P_Y :  tr1[A gb_lam P_Xbar] tr3[B gb^lam P_Ybar] / 16,
*   hat lines traced with normalisation tr(1) = 1 (external states four-dimensional).
* Output: coefficients of kb2^n1 kh2^n2 dk^a dW dWx^. dN dNx^. ; radial integration and D -> 4 in b2_box.py.
Off Statistics;
Symbols nh,xW,xN,dk,dW,dWx,dN,dNx,kb2,kh2,l1,r1,h1,l2,r2,h2,l3,r3,h3,l4,r4,h4;
Vectors kb,kh;
Indices mu,rho,lam;
Dimension nh;
Indices al,be;
Dimension 4;
#define PL1 "(g7_(1)/2)"
#define PR1 "(g6_(1)/2)"
#define PL3 "(g7_(3)/2)"
#define PR3 "(g6_(3)/2)"
#define K1 "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define K3 "(g_(3,kb)+g5_(3)*g_(4,kh))"
* ---------------- BMHV vertices
#define Nb1 "g_(1,rho)*(l1*`PL1'+r1*`PR1')"
#define Nh1 "g5_(1)*g_(2,al)*h1"
#define Nk1 "(g_(1,kb)*(l1*`PL1'+r1*`PR1')+g5_(1)*g_(2,kh)*h1)"
#define Nb2 "g_(1,rho)*(l2*`PL1'+r2*`PR1')"
#define Nh2 "g5_(1)*g_(2,al)*h2"
#define Nk2 "(g_(1,kb)*(l2*`PL1'+r2*`PR1')+g5_(1)*g_(2,kh)*h2)"
#define Nb3 "g_(3,rho)*(l3*`PL3'+r3*`PR3')"
#define Nh3 "g5_(3)*g_(4,al)*h3"
#define Nk3 "(g_(3,kb)*(l3*`PL3'+r3*`PR3')+g5_(3)*g_(4,kh)*h3)"
#define Nb4 "g_(3,rho)*(l4*`PL3'+r4*`PR3')"
#define Nh4 "g5_(3)*g_(4,al)*h4"
#define Nk4 "(g_(3,kb)*(l4*`PL3'+r4*`PR3')+g5_(3)*g_(4,kh)*h4)"
#define Wm1 "g_(1,mu)*`PL1'"
#define Wk1 "g_(1,kb)*`PL1'"
#define Wm3 "g_(3,mu)*`PL3'"
#define Wk3 "g_(3,kb)*`PL3'"
* weights of the propagator pieces
#define Fb "1"
#define Fh "1"
#define Fk "(-(1-xN)*dNx)"
#define Vm "1"
#define Vk "(-(1-xW)*dWx)"
* ---------------- NDR vertices (chirality to the right end; coupling lf)
#define nb1 "g_(1,rho)*l1"
#define nh1 "g5_(1)*g_(2,al)*l1"
#define nk1 "`K1'*l1"
#define nb2 "g_(1,rho)*l2"
#define nh2 "g5_(1)*g_(2,al)*l2"
#define nk2 "`K1'*l2"
#define nb3 "g_(3,rho)*l3"
#define nh3 "g5_(3)*g_(4,al)*l3"
#define nk3 "`K3'*l3"
#define nb4 "g_(3,rho)*l4"
#define nh4 "g5_(3)*g_(4,al)*l4"
#define nk4 "`K3'*l4"
#define wm1 "g_(1,mu)"
#define wq1 "g5_(1)*g_(2,be)"
#define wk1 "`K1'"
#define wm3 "g_(3,mu)"
#define wq3 "g5_(3)*g_(4,be)"
#define wk3 "`K3'"
#define vm "1"
#define vq "1"
#define vk "(-(1-xW)*dWx)"

* ---------------- BMHV diagrams
L B13 = -dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,k}
  + `F`n''*`V`w''*`N`n'1'*`K1'*`W`w'1' * `N`n'3'*`K3'*`W`w'3'
#enddo
#enddo
  );
L B23 = +dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,k}
  + `F`n''*`V`w''*`W`w'1'*`K1'*`N`n'2' * `N`n'3'*`K3'*`W`w'3'
#enddo
#enddo
  );
L B14 = +dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,k}
  + `F`n''*`V`w''*`N`n'1'*`K1'*`W`w'1' * `W`w'3'*`K3'*`N`n'4'
#enddo
#enddo
  );
L B24 = -dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,k}
  + `F`n''*`V`w''*`W`w'1'*`K1'*`N`n'2' * `W`w'3'*`K3'*`N`n'4'
#enddo
#enddo
  );
* ---------------- NDR diagrams (chirality P_L appended on each line)
L N13 = -dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,q,k}
  + `F`n''*`v`w''*`n`n'1'*`K1'*`w`w'1'*`PL1' * `n`n'3'*`K3'*`w`w'3'*`PL3'
#enddo
#enddo
  );
L N23 = +dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,q,k}
  + `F`n''*`v`w''*`w`w'1'*`K1'*`n`n'2'*`PL1' * `n`n'3'*`K3'*`w`w'3'*`PL3'
#enddo
#enddo
  );
L N14 = +dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,q,k}
  + `F`n''*`v`w''*`n`n'1'*`K1'*`w`w'1'*`PL1' * `w`w'3'*`K3'*`n`n'4'*`PL3'
#enddo
#enddo
  );
L N24 = -dk^2*dW*dN*(0
#do n={b,h,k}
#do w={m,q,k}
  + `F`n''*`v`w''*`w`w'1'*`K1'*`n`n'2'*`PL1' * `w`w'3'*`K3'*`n`n'4'*`PL3'
#enddo
#enddo
  );
.sort
* ---------------- projections onto gammabar P_X (x) gammabar P_Y
#do D={B13,B23,B14,B24,N13,N23,N14,N24}
L `D'LL = `D'*g_(1,lam)*`PR1'*g_(3,lam)*`PR3'/16;
L `D'LR = `D'*g_(1,lam)*`PR1'*g_(3,lam)*`PL3'/16;
L `D'RL = `D'*g_(1,lam)*`PL1'*g_(3,lam)*`PR3'/16;
L `D'RR = `D'*g_(1,lam)*`PL1'*g_(3,lam)*`PL3'/16;
#enddo
.sort
Drop B13,B23,B14,B24,N13,N23,N14,N24;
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
id kb.kb = kb2;
id kh.kh = kh2;
if (count(i_,1)) exit "imaginary unit left";
.sort
Format 120;
#do D={B13,B23,B14,B24,N13,N23,N14,N24}
#do P={LL,LR,RL,RR}
#write <b1_box.txt> "`D'`P' = %E;", `D'`P'
#enddo
#enddo
Bracket dk,dW,dWx,dN,dNx,kb2,kh2,nh;
Print +s B13LL,N13LL,B23LL,N23LL;
.end
