#-
#include ../trackM4/form_hdr.txt
* Track J6e (b): copy of calc/trackJ6d/b1_box.frm (diagrams unchanged) with a second projection P2 that
* separates the antisymmetric hat-pair structures, plus reference structures; see x2_box.py.
* Original header: one-loop W-N box (N = photon or Z) for a charged-current four-fermion amplitude at zero external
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
Indices mu,rho,lam,i1,i2,i3;
Dimension nh;
Indices al,be,cc,dd,a1,a2,a3;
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

* ---------------- reference structures (P_L at the right end of each line)
* HV: tree T and the tau structure  sum_{a,b} ghat^a ghat^b gb^mu P_L (x) ghat_a ghat_b gb_mu P_L
L RT = g_(1,mu)*`PL1'*g_(3,mu)*`PL3';
L RH = g5_(1)*g_(2,al)*g5_(1)*g_(2,be)*g_(1,mu)*`PL1' * g5_(3)*g_(4,al)*g5_(3)*g_(4,be)*g_(3,mu)*`PL3';
* NDR (D-dim indices split bar + hat): B1 = g^r (x) g_r ; U = g^a g^r g^b (x) g_a g_r g_b ; C = g^a g^r g^b (x) g_b g_r g_a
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
L RB1 = (`bR'*`PL1'*`cbR'*`PL3' + `hR'*`PL1'*`chR'*`PL3');
L RU = 0
#do A={b,h}
#do R={b,h}
#do B={b,h}
 + ``A'A'*``R'R'*``B'B'*`PL1' * `c`A'A'*`c`R'R'*`c`B'B'*`PL3'
#enddo
#enddo
#enddo
 ;
L RC = 0
#do A={b,h}
#do R={b,h}
#do B={b,h}
 + ``A'A'*``R'R'*``B'B'*`PL1' * `c`B'B'*`c`R'R'*`c`A'A'*`PL3'
#enddo
#enddo
#enddo
 ;
.sort
* ---------------- projections: P1 = tr1[A gb_lam P_R] tr3[B gb^lam P_R]/16 (hat traces normalised to 1), as J6d;
*                  P2 = the same with ghat_cc ghat_dd appended on hat line 2 and ghat_dd ghat_cc on hat line 4.
#do D={B13,B23,B14,B24,N13,N23,N14,N24,RT,RH,RB1,RU,RC}
L `D'P1 = `D'*g_(1,lam)*`PR1'*g_(3,lam)*`PR3'/16;
L `D'P2 = `D'*g_(1,lam)*`PR1'*g_(3,lam)*`PR3'*g_(2,cc)*g_(2,dd)*g_(4,dd)*g_(4,cc)/16;
#enddo
.sort
Drop B13,B23,B14,B24,N13,N23,N14,N24,RT,RH,RB1,RU,RC;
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
#do D={B13,B23,B14,B24,N13,N23,N14,N24,RT,RH,RB1,RU,RC}
#do P={P1,P2}
#write <x1_box.txt> "`D'`P' = %E;", `D'`P'
#enddo
#enddo
Print +s RTP1,RTP2,RHP1,RHP2,RB1P1,RB1P2,RUP1,RUP2,RCP1,RCP2;
.end
