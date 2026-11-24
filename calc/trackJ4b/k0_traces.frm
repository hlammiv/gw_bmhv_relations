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
* Track J4b, k0: FORM cross-check of the 4D traces used in k1_photon_rule.py (python recursion there).
* Vectors k, l, p are 4D (BMHV numerators); q = k - l is the photon momentum.
#-
Off statistics;
Dimension 4;
Vectors k,l,p;
Index mu;
Symbols kk,kl,kp,ll,lp,pp;
Local TVg  = g_(1,p)*(g_(1,l)+g_(1,p))*g_(1,p)*g_(1,l);
Local TVx  = (g_(1,k)-g_(1,l))*g_(1,p)*(g_(1,k)-g_(1,l))*(g_(1,l)+g_(1,p))*g_(1,p)*g_(1,l);
Local TSag = g_(1,p)*g_(1,l)*g_(1,k)*g_(1,p);
Local TSax = g_(1,p)*(g_(1,k)-g_(1,l))*g_(1,l)*(g_(1,k)-g_(1,l))*g_(1,k)*g_(1,p);
Local TSbg = (g_(1,k)+g_(1,p))*(g_(1,l)+g_(1,p));
Local TSbx = (g_(1,k)+g_(1,p))*(g_(1,k)-g_(1,l))*(g_(1,l)+g_(1,p))*(g_(1,k)-g_(1,l));
* gamma_s X gamma^s = -2 X for three-gamma X (used for the Feynman-gauge parts): check
Local CHK  = g_(1,mu)*g_(1,p)*g_(1,mu)*(g_(1,l)+g_(1,p))*g_(1,p)*g_(1,l)
           + 2*g_(1,p)*(g_(1,l)+g_(1,p))*g_(1,p)*g_(1,l);
trace4,1;
.sort
id k.k = kk; id k.l = kl; id k.p = kp; id l.l = ll; id l.p = lp; id p.p = pp;
Format nospaces;
Format 255;
Print;
.end
