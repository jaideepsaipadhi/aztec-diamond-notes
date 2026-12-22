"""Condition (H_X): for X on a cut from the bubble to the far side,  max(c_X-c_b, V1) + max(c_w-c_X, V2) < h(u*),
c_X = bottleneck value: least c such that a and g are joined in {Lam_X <= c}; V1 = max over (delta,a) of Lam_X-Lam_b, V2 = max over (beta,g) of Lam_w-Lam_X."""
import numpy as np,heapq,json
from scipy.optimize import minimize_scalar
from fock import *
from aztec import P,C,rate
def lam(f,m): return lambda u: sum(k*np.log(abs(f.E(x,u))+1e-300) for k,x in zip(m,(f.a,f.b,f.g,f.b2)) if k)
def cX(f,X,Y,nx=240,ny=40):
    x=(np.arange(nx)+.5)/nx; y=np.linspace(0,f.T/2,ny); L=lam(f,(X,-Y,1-X,-(1-Y)))(x[None,:]+1j*y[:,None])
    s=int(f.a*nx)%nx; t=int(f.g*nx)%nx; D=np.full(L.shape,np.inf); D[0,s]=L[0,s]; H=[(L[0,s],0,s)]
    while H:
        d,i,j=heapq.heappop(H)
        if d>D[i,j]: continue
        if (i,j)==(0,t): return d
        for a in (-1,0,1):
            for b in (-1,0,1):
                k,l=i+a,(j+b)%nx
                if 0<=k<ny:
                    v=max(d,L[k,l])
                    if v<D[k,l]: D[k,l]=v; heapq.heappush(H,(v,k,l))
def mx(F,lo,hi): g=np.linspace(lo+1e-4,hi-1e-4,1500); return max(F(g))
def margin(f,p,r,cut):
    Lb=lam(f,(p,0,1-p,-1)); Lw=lam(f,(0,-r,1,-(1-r))); g=np.linspace(f.a+1e-5,f.g-1e-5,20001); cb=Lb(g).max(); g=np.linspace(f.b2-1+1e-5,f.b-1e-5,20001); cw=Lw(g).min()
    g=np.linspace(f.a+1e-5,f.b-1e-5,20001); hu=(Lw(g)-Lb(g)).min(); o=[]
    for X,Y in cut:
        LX=lam(f,(X,-Y,1-X,-(1-Y))); c=cX(f,X,Y); V1=mx(lambda u:LX(u)-Lb(u),f.b2-1,f.a); V2=mx(lambda u:Lw(u)-LX(u),f.b,f.g); o.append((hu-max(c-cb,V1)-max(cw-c,V2), c-cb-V1, cw-c-V2))
    return np.array(o), hu-(cw-cb)
if __name__=='__main__':
    for k in P:
        f=F(*P[k]); print(k,"c at centre",round(cX(f,.5,.5),4))
        for p,r in C[:6]+[(.05,.05),(.2,.2),(.3,.3)]:
            if not rate(f,p,r)['direct'] or p>=.5: continue
            for nm,cut in (('down',[(.5,y) for y in np.linspace(.5,1,11)]),('right',[(x,.5) for x in np.linspace(.5,1,11)]),('diag',[(x,x) for x in np.linspace(.5,1,11)])):
                o,R=margin(f,p,r,cut); print("  p,r",p,r,nm,"r %.4f min margin %.4f  (at centre %.4f)  V1 matters %d V2 matters %d"%(R,o[:,0].min(),o[0,0],(o[:,1]<0).sum(),(o[:,2]<0).sum()),flush=True)
