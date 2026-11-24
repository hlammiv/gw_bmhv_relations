# Referee J6: assemble direct Ward-identity result (r1_wi.out) with explicit SM matrices,
# compare with the worker's general formula (re-implemented here from the note) and table.
import re, itertools, random
import sympy as sp
from sympy import Rational as R, I, Matrix, zeros, eye, sqrt

txt = open('r1_wi.out').read()
syms = sp.symbols('xi l1 r1 h1 l2 r2 h2 aL aR Gam ep')
xi_s,l1,r1,h1,l2,r2,h2,aL,aR,Gam,ep = syms
def grab(name):
    m = re.search(name + r' =\s*(.*?);', txt, re.S)
    return sp.expand(sp.sympify(m.group(1).replace('\n',''), locals={s.name:s for s in syms}))
Fx, Bx, Sx = grab('F'), grab('B'), grab('S')
assert sp.expand(Bx+Sx) == 0   # total derivative
print("B + S = 0 (total derivative):", True)

# ---------- SM matrices: basis (u r,g,b ; d r,g,b ; nu ; e)
def gm():
    l = []
    def M(entries):
        m = zeros(3,3)
        for (i,j),v in entries.items(): m[i,j] = v
        return m
    l.append(M({(0,1):1,(1,0):1})); l.append(M({(0,1):-I,(1,0):I})); l.append(M({(0,0):1,(1,1):-1}))
    l.append(M({(0,2):1,(2,0):1})); l.append(M({(0,2):-I,(2,0):I}))
    l.append(M({(1,2):1,(2,1):1})); l.append(M({(1,2):-I,(2,1):I}))
    l.append(M({(0,0):1,(1,1):1,(2,2):-2})/sqrt(3))
    return [x/2 for x in l]
lam = gm()
def emb(col, flav):  # col 3x3 on quarks, flav 2x2 (same on quark doublet and lepton doublet) -> 8x8
    m = zeros(8,8)
    return m
def quark_col(t):   # t (x) 1_flavour on quarks
    m = zeros(8,8)
    for f in range(2):
        for i in range(3):
            for j in range(3): m[3*f+i,3*f+j] = t[i,j]
    return m
def flav(q2, l2m):  # 2x2 flavour matrix on quarks (x) 1_colour, 2x2 on leptons
    m = zeros(8,8)
    for f in range(2):
        for g in range(2):
            for i in range(3): m[3*f+i,3*g+i] = q2[f,g]
            m[6+f,6+g] = l2m[f,g]
    return m
s1 = Matrix([[0,1],[1,0]])/2; s2 = Matrix([[0,-I],[I,0]])/2; s3 = Matrix([[1,0],[0,-1]])/2
Q = flav(sp.diag(R(2,3),R(-1,3)), sp.diag(0,-1))
T3 = flav(s3,s3)

def build(g, gp, gs, cg, cZ, cs, neg=None):
    n = sqrt(g**2+gp**2); sw = gp/n; cw = g/n; e = g*sw
    TL, TR, TH, names = [], [], [], []
    for a in range(8):
        t = gs*quark_col(lam[a]); TL.append(t); TR.append(t); TH.append(cs*t); names.append('G%d'%(a+1))
    for s,nm in ((s1,'W1'),(s2,'W2')):
        TL.append(g*flav(s,s)); TR.append(zeros(8,8)); TH.append(zeros(8,8)); names.append(nm)
    TL.append(g/cw*(T3 - sw**2*Q)); TR.append(-g/cw*sw**2*Q); TH.append(-cZ*e*(sw/cw)*Q); names.append('Z')
    TL.append(e*Q); TR.append(e*Q); TH.append(cg*e*Q); names.append('A')
    if neg is not None: TH[10] = neg*g*flav(s1,s1)
    N = len(TL)
    f = sp.MutableDenseNDimArray.zeros(N,N,N)
    # SU(3)
    for a in range(8):
        for b in range(8):
            c = lam[a]*lam[b]-lam[b]*lam[a]
            for d in range(8):
                v = sp.nsimplify((c*lam[d]).trace()*2/I)
                if v != 0: f[a,b,d] = gs*v
    # electroweak: f^{W1 W2 W3} = g, W3 = cw Z + sw A
    def setf(a,b,c,v):
        for (i,j,k),sg in (((a,b,c),1),((b,c,a),1),((c,a,b),1),((b,a,c),-1),((a,c,b),-1),((c,b,a),-1)):
            f[i,j,k] = sg*v
    setf(8,9,10,g*cw); setf(8,9,11,g*sw)
    return TL,TR,TH,f,names,dict(sw=sw,cw=cw,e=e)

def check_algebra(T,f):
    N=len(T)
    for a in range(N):
        for b in range(N):
            c = T[a]*T[b]-T[b]*T[a]
            rhs = zeros(8,8)
            for d in range(N):
                if f[a,b,d]!=0: rhs += I*f[a,b,d]*T[d]
            assert (c-rhs).applyfunc(sp.simplify) == zeros(8,8), (a,b)

def words(expr, xi):
    """split polynomial in tags -> list of (coef_ep, coef_pole, tagtuple)"""
    out=[]
    P = sp.Poly(expr.subs(xi_s,xi), l1,r1,h1,l2,r2,h2,aL,aR,Gam,ep)
    for mon,c in P.terms():
        out.append((mon,c))
    return out

def direct_Y(TLs,TRs,THs,f,a,xi):
    """finite part and pole part of Y_L^a = F - i f B + S T_L^a (projection on gbar P_L)."""
    N=len(TLs)
    fin = zeros(8,8); pole = zeros(8,8)
    def acc(mon,c,mat):
        nonlocal fin,pole
        assert mon[8]==1
        if mon[9]==1: fin += c*mat
        else: pole += c*mat
    pick = lambda il,ir,ih,b: (TLs[b] if il else TRs[b] if ir else THs[b])
    for mon,c in words(Fx,xi):
        m = zeros(8,8)
        A = TLs[a] if mon[6] else TRs[a]
        for b in range(N):
            m += pick(mon[3],mon[4],mon[5],b)*A*pick(mon[0],mon[1],mon[2],b)
        acc(mon,c,m)
    for mon,c in words(Bx,xi):
        m = zeros(8,8)
        for b in range(N):
            for cc in range(N):
                if f[a,b,cc]!=0:
                    m += -I*f[a,b,cc]*pick(mon[3],mon[4],mon[5],b)*pick(mon[0],mon[1],mon[2],cc)
        acc(mon,c,m)
    Sfin = zeros(8,8); Spole=zeros(8,8)
    for mon,c in words(Sx,xi):
        m = zeros(8,8)
        for b in range(N):
            m += pick(mon[3],mon[4],mon[5],b)*pick(mon[0],mon[1],mon[2],b)
        if mon[9]==1: Sfin += c*m
        else: Spole += c*m
    fin += Sfin*TLs[a]; pole += Spole*TLs[a]
    return fin, pole, Sfin

def worker_formula(TL,TR,TH,f,a,xi):
    """x_L, y_L, kappa_L of the note, eqs (x),(y)."""
    N=len(TL)
    kap = zeros(8,8); y = zeros(8,8)
    DT = TR[a]-TL[a]
    for b in range(N):
        kap += -R(1)*(2+xi)/3*TH[b]*TH[b] + (1-xi)/R(6)*(TL[b]*TH[b]+TH[b]*TL[b])
        W = TH[b]*TL[a]-TR[a]*TH[b]
        for c in range(N):
            if f[a,b,c]!=0: W += I*f[a,b,c]*TH[c]
        y += -(2+xi)/R(3)*TH[b]*W + (1-xi)/R(6)*TL[b]*W + (5+xi)/R(6)*TL[b]*DT*TL[b] \
             + (1-xi)/R(6)*(TH[b]*DT*TH[b] + 2*TL[b]*DT*TH[b] + TH[b]*DT*TL[b])
    x = kap*TL[a]-TL[a]*kap
    return x,y,kap

def run(g,gp,gs,cg,cZ,cs,xi,neg=None,verbose=True):
    TL,TR,TH,f,names,par = build(g,gp,gs,cg,cZ,cs,neg)
    check_algebra(TL,f); check_algebra(TR,f)
    res = {}
    ok_all = True
    for chir in 'LR':
        A,Bm = (TL,TR) if chir=='L' else (TR,TL)
        for a in range(len(TL)):
            if a not in (0,3,7,8,9,10,11): continue
            fin,pole,Sfin = direct_Y(A,Bm,TH,f,a,xi)
            fin0,pole0,Sfin0 = direct_Y(A,A,A,f,a,xi)   # symmetric (NDR-equivalent) reference
            Yd = (fin-fin0).applyfunc(sp.simplify); pd = (pole-pole0).applyfunc(sp.simplify)
            x,y,kap = worker_formula(A,Bm,TH,f,a,xi)
            dS = (Sfin-Sfin0)
            xdir = (dS*A[a]-A[a]*dS)
            d1 = (Yd + y).applyfunc(sp.simplify)       # expect Y_diff = - y
            d2 = (xdir + x).applyfunc(sp.simplify)     # expect [dS,T] = - x
            ok = d1==zeros(8,8) and d2==zeros(8,8) and pd==zeros(8,8)
            ok_all &= ok
            res[(chir,names[a])] = (x,y,kap,Yd,dS,pole0.applyfunc(sp.simplify))
            if verbose:
                print("  %s a=%-3s  pole(diff)=0:%s  Ydirect=-y_worker:%s  [dS,T]=-x:%s  | y=0:%s x=0:%s refpole=0:%s"%(
                    chir,names[a],pd==zeros(8,8),d1==zeros(8,8),d2==zeros(8,8),
                    y.applyfunc(sp.simplify)==zeros(8,8), x.applyfunc(sp.simplify)==zeros(8,8), res[(chir,names[a])][5]==zeros(8,8)))
    return ok_all,res,(TL,TR,TH,f,names,par)

if __name__=='__main__':
    pts = [ (R(3),R(4),R(7,5),R(1),R(0),R(1),R(1)),      # S2, Feynman
            (R(3),R(4),R(7,5),R(1),R(0),R(1),R(2,7)),    # S2
            (R(5),R(12),R(3,2),R(0),R(0),R(0),R(5,3)),   # S0
            (R(5),R(12),R(3,2),R(0),R(0),R(1),R(5,3)),   # S1
            (R(8),R(15),R(2),R(1),R(1),R(1),R(-3,4)),    # S3
            (R(8),R(15),R(2),R(2,3),R(-5,7),R(3,11),R(9,4)), # generic
          ]
    for p in pts:
        print("point g,gp,gs,c_gamma,c_Z,c_s,xi =",p)
        ok,_,_ = run(*p)
        print("  ALL OK:",ok)
    print("negative control (That^Z -> kappa g tau1/2):")
    ok,res,_ = run(R(3),R(4),R(7,5),R(1),R(0),R(1),R(2,7),neg=R(1,3))
    print("  ALL OK (direct = formula):",ok)
