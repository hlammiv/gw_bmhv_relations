#-
#: WorkSpace 10M
#: MaxTermSize 300K
#: LargeSize 30M
#: SmallSize 5M
#: SmallExtension 10M
#: TermsInSmall 100K
#: SubLargeSize 5M
#: SubSmallSize 1M
#: SubSmallExtension 2M
#: SubTermsInSmall 10K
#: ScratchSize 10M
#: HideSize 10M
#: Threads 1
* refJ4b r0: 4D traces of the photon defect integrands (referee's own derivation, see report Sec. 1).
* Ordering derived from tr[S(k+p) g^mu S(k) g^s S(l) g^nu S(l+p) g^r] etc., defect at mu, p_nu contracted.
Off statistics;
Dimension 4;
Vectors k,l,p,q;
Index r,s;
Symbols kk,kl,kp,ll,lp,pp;
* V: tr[ pslash g^s lslash pslash (l+p)slash g^r ] D_rs(q)
Local Vg = g_(1,p)*g_(1,s)*g_(1,l)*g_(1,p)*(g_(1,l)+g_(1,p))*g_(1,s);
Local Vx = g_(1,p)*g_(1,q)*g_(1,l)*g_(1,p)*(g_(1,l)+g_(1,p))*g_(1,q);
* Sa: tr[ pslash g^s lslash g^r kslash pslash ]
Local Sag = g_(1,p)*g_(1,s)*g_(1,l)*g_(1,s)*g_(1,k)*g_(1,p);
Local Sax = g_(1,p)*g_(1,q)*g_(1,l)*g_(1,q)*g_(1,k)*g_(1,p);
* Sb: tr[ pslash pslash (k+p)slash g^s (l+p)slash g^r ]
Local Sbg = g_(1,p)*g_(1,p)*(g_(1,k)+g_(1,p))*g_(1,s)*(g_(1,l)+g_(1,p))*g_(1,s);
Local Sbx = g_(1,p)*g_(1,p)*(g_(1,k)+g_(1,p))*g_(1,q)*(g_(1,l)+g_(1,p))*g_(1,q);
* V soft gauge part (q -> k at leading power)
Local VxS = g_(1,p)*g_(1,k)*g_(1,l)*g_(1,p)*(g_(1,l)+g_(1,p))*g_(1,k);
* fermion one-loop fixed-mode Ward defect at zero momentum, projected with tr[g_a ... g^a]/16 (index a=r here)
* insertion structure: g^s [khat^2 g^a / (k^2)^2] g^r D_rs(k)
Local Yg = g_(1,r)*g_(1,s)*g_(1,r)*g_(1,s)/16;
Local Yx = g_(1,r)*g_(1,k)*g_(1,r)*g_(1,k)/16;
trace4,1;
id q = k - l;
.sort
id k.k = kk; id k.l = kl; id k.p = kp; id l.l = ll; id l.p = lp; id p.p = pp;
Format nospaces;
Format 255;
Print;
.end
