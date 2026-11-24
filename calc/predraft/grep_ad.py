import re,sys,glob,os
A=re.compile(r"anomalous dimension|RGE|renormali[sz]ation group|beta.function|gamma_\\psi|gamma_\{\\psi",re.I)
B=re.compile(r"naive|NDR|na\\\"ive|scheme.depend|Machacek|Maito:2022|2208\.09006|finite counterterm|finite symmetry|scheme change|scheme transformation|finite renormali",re.I)
for d in sys.argv[1:]:
    D=glob.glob(d+"_*")[0]; print("===",D); n=0
    for f in glob.glob(D+"/src/**/*.tex",recursive=True):
        L=open(f,errors="replace").read().split("\n")
        for i,l in enumerate(L):
            if l.lstrip().startswith("%"): continue
            if A.search(l) and B.search(l):
                m=A.search(l); s=max(0,m.start()-200)
                # show only if within 300 chars
                ok=any(abs(a.start()-b.start())<300 for a in A.finditer(l) for b in B.finditer(l))
                if ok and n<8:
                    a=[x for x in A.finditer(l)][0]
                    bb=min(B.finditer(l),key=lambda b:min(abs(b.start()-x.start()) for x in A.finditer(l)))
                    lo=max(0,min(a.start(),bb.start())-200); print(f"{os.path.basename(f)}:{i+1}: ...{l[lo:lo+650]}"); n+=1
