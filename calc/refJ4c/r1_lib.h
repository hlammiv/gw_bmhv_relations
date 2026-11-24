* refJ4c r1_lib.h : own BMHV engine (referee code, nothing shared with calc/trackJ4c).
* Minkowski P&S rules; loop momenta K, L (full d-dim), external pv (4-dim, bar only).
* Chains CH(...) are written outgoing -> incoming; tokens:
*   bar vectors pv,kb,lb ; hat vectors kh,lh ; bar indices ; g5v (gamma5) ;
*   SLF(c1,c2,c3) = full slash of c1 p + c2 k + c3 l ; SLB(...) = its bar part ; PR, PL projectors.
* gamma5 anticommutes with bar, commutes with hat (BMHV).  Hats are moved to the right of all bars
* (graded tensor product Cl(4) x Cl(n)); then tr = tr_bar * tr_hat / 4.  A single leftover gamma5 gives
* an epsilon tensor fully contracted with at most three vectors (kb, lb, pv) -> 0.
S xi,dd,kk,kl,ll,kp,lp,pp,hk,hl,hkl,ipp,kap,cf,dl2,dl1,
  dK,dL,dPK,dPKL,dPL,dKL,dKmL,c1,c2,c3,n1,n2,n3,Kp,Lp,Xp;
V pv,kb,lb,kh,lh,K,L,g5v,vw1,vw2;
Index iw1,iw2;
Index mu,d1,d2,d3,d4,rho;
Index r1=dd,r2=dd,r3=dd,s1=dd,s2=dd,t1=dd,t2=dd;
Set barv: pv,kb,lb;
Set hatv: kh,lh;
Set barI: mu,d1,d2,d3,d4,rho;
NF CH;
CF SLF,SLB,PR,PL;

#procedure chainreduce
repeat;
  id CH(?a,SLF(c1?,c2?,c3?),?b) = c1*CH(?a,pv,?b)+c2*CH(?a,kb,?b)+c3*CH(?a,lb,?b)+c2*CH(?a,kh,?b)+c3*CH(?a,lh,?b);
  id CH(?a,SLB(c1?,c2?,c3?),?b) = c1*CH(?a,pv,?b)+c2*CH(?a,kb,?b)+c3*CH(?a,lb,?b);
  id CH(?a,PR,?b) = 1/2*CH(?a,?b)+1/2*CH(?a,g5v,?b);
  id CH(?a,PL,?b) = 1/2*CH(?a,?b)-1/2*CH(?a,g5v,?b);
endrepeat;
repeat;
  id CH(?a,g5v,g5v,?b) = CH(?a,?b);
  id CH(?a,g5v,vw1?barv,?b) = -CH(?a,vw1,g5v,?b);
  id CH(?a,g5v,iw1?barI,?b) = -CH(?a,iw1,g5v,?b);
  id CH(?a,g5v,vw1?hatv,?b) = CH(?a,vw1,g5v,?b);
endrepeat;
id CH(?a,g5v) = 0;
repeat;
  id CH(?a,vw1?hatv,vw2?barv,?b) = -CH(?a,vw2,vw1,?b);
  id CH(?a,vw1?hatv,iw1?barI,?b) = -CH(?a,iw1,vw1,?b);
endrepeat;
repeat;
  id CH(vw1?barv,?a) = g_(1,vw1)*CH(?a);
  id CH(iw1?barI,?a) = g_(1,iw1)*CH(?a);
  id CH(vw1?hatv,?a) = g_(2,vw1)*CH(?a);
endrepeat;
id CH = gi_(1)*gi_(2);
.sort
tracen,1;
.sort
tracen,2;
.sort
multiply 1/4;
* bar products -> full - hat ; hat products ; full products (Minkowski)
id kb.kb = kk-hk; id kb.lb = kl-hkl; id lb.lb = ll-hl; id kb.pv = kp; id lb.pv = lp; id pv.pv = pp;
id kh.kh = hk; id kh.lh = hkl; id lh.lh = hl;
id K.K = kk; id K.L = kl; id L.L = ll; id K.pv = kp; id L.pv = lp;
#endprocedure

#procedure fulldots
id K(iw1?barI) = kb(iw1);
id L(iw1?barI) = lb(iw1);
id K.K = kk; id K.L = kl; id L.L = ll; id K.pv = kp; id L.pv = lp;
#endprocedure

#procedure wickhat
* Minkowski -> Euclidean for hats, then hat moments (Euclidean, perp to Q, Q.Q = 1)
id hk = -hk; id hl = -hl; id hkl = -hkl;
.sort
Multiply hk*hl*hkl;
id hk^n1?*hl^n2?*hkl^n3? = HR(n1-1,n2-1,n3-1);
.sort
#endprocedure
