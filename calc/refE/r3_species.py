"""Referee recomputation of the 2D 'species formula' with explicit 2x2 matrices (independent of the author's quaternion code),
   including NON-separable W and W of both signs, which the author's eight cases do not contain."""
import numpy as np
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1.,-1]).astype(complex); I2=np.eye(2,dtype=complex)
def Dmat(v1,v2,W):  return 1j*(v1[...,None,None]*s1+v2[...,None,None]*s2)+W[...,None,None]*I2
def T(op,q,N):
    v,W,dv,dW=op
    n=(np.arange(N)+0.5)*2*np.pi/N-np.pi; p1,p2=np.meshgrid(n,n,indexing='ij')
    S=lambda a,b: np.linalg.inv(Dmat(*v(a,b),W(a,b)))
    Sp=S(p1,p2); Sq=S(p1+q[0],p2+q[1]); Ws=(W(p1,p2)+W(p1+q[0],p2+q[1]))
    out=[]
    for nu in range(2):
        a,b=p1+q[0]/2,p2+q[1]/2
        d1,d2=dv(nu,a,b); V=1j*(d1[...,None,None]*s1+d2[...,None,None]*s2)+dW(nu,a,b)[...,None,None]*I2
        M=Sp@V@Sq
        tr=np.einsum('ij,...ji->...',s3,M)
        out.append(-np.sum(Ws*tr)/N**2)
    return np.array(out)
def c_of(op,kq,N):
    q=2*np.pi*kq/N
    Ta=T(op,np.array([q,0.]),N); Tb=T(op,np.array([0.,q]),N)
    return 0.5*(Ta[1]/(-1j*q/np.pi)+Tb[0]/(1j*q/np.pi))
z=lambda a: np.zeros_like(a)
def sep_v(f,df): return (lambda a,b:(f(a),f(b))),(lambda nu,a,b:(df(a),z(a)) if nu==0 else (z(a),df(b)))
vn,dvn=sep_v(np.sin,np.cos)
v2,dv2=sep_v(lambda p:np.sin(p)+np.sin(2*p),lambda p:np.cos(p)+2*np.cos(2*p))
ops={
 "Wilson r=1 (author: +1)":(vn,lambda a,b:2-np.cos(a)-np.cos(b),dvn,lambda nu,a,b:np.sin(a) if nu==0 else np.sin(b),1),
 "v=sin p+sin 2p, W=sum(1-cos 2p)/2 (author: +4)":(v2,lambda a,b:1-.5*np.cos(2*a)-.5*np.cos(2*b),dv2,lambda nu,a,b:np.sin(2*a) if nu==0 else np.sin(2*b),4),
 # non-separable: massless at (0,0),(pi,pi) [chi=+1 each]; massive (pi,0),(0,pi) [chi=-1, W=2]  -> c = +2
 "naive v, W=1-cos p1 cos p2 (non-separable)":(vn,lambda a,b:1-np.cos(a)*np.cos(b),dvn,lambda nu,a,b:np.sin(a)*np.cos(b) if nu==0 else np.cos(a)*np.sin(b),2),
 # sign-changing W: massless at (0,pi),(pi,0) [chi=-1 each]; massive (0,0) W=+2, (pi,pi) W=-2 [chi=+1 each] -> c = -2
 "naive v, W=cos p1+cos p2 (both signs of mass)":(vn,lambda a,b:np.cos(a)+np.cos(b),dvn,lambda nu,a,b:-np.sin(a) if nu==0 else -np.sin(b),-2),
 # anisotropic slopes + mixed: v1 = sin p1, v2 = sin p2 + 0.5 sin p1 (det dv still +-1 pattern), Wilson W -> c = +1
 "sheared v=(sin p1, sin p2+0.5 sin p1), Wilson W":((lambda a,b:(np.sin(a),np.sin(b)+.5*np.sin(a))),lambda a,b:2-np.cos(a)-np.cos(b),
      (lambda nu,a,b:(np.cos(a),.5*np.cos(a)) if nu==0 else (z(a),np.cos(b))),lambda nu,a,b:np.sin(a) if nu==0 else np.sin(b),1),
}
N=768
for name,(v,W,dv,dW,exp) in ops.items():
    op=(v,W,dv,dW); c4=c_of(op,4,N); c8=c_of(op,8,N); ex=(4*c4-c8)/3
    print(f"{name:52s} c(kq=4)={c4.real:+.4f} c(kq=8)={c8.real:+.4f} extrap={ex.real:+.4f} (imag {abs(ex.imag):.1e})  -sum_massive chi = {exp:+d}")
print("r3 done")
