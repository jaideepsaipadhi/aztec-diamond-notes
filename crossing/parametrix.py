"""Direct test: P = explicit approximate inverse of K_lambda (twisted along the axis below the centre). ||K_lambda P - I|| should be O(n^C e^{-kappa n}) (entries on the axis)."""
import numpy as np
from flint import acb,arb,ctx
from precise_core import *
def run(n,lam_,N=90):
    ctx.prec=30*n//2+300; h=H(PR['sym']); d=lambda i,j: off(h,f0.ex(i,j,0)); z=-h.t+n*(h.A[2]-h.A[1]); z=z-round(float(z)); I=acb(0,1); K_=range(-14,15)
    line=lambda c:[acb(arb(c),(arb(2*m+1)/(2*N)-arb(1)/2)*h.T) for m in range(N)]
    # jump of P across the axis: top: (e^l-1)*loop Re zeta=-1/4 ; bottom: loop Re zeta=1/4 ; eta on Re=0 and Re=1/2 (difference = circle round beta)
    Th=lambda v,l: sum(((-h.pi*(k+v)*(k+v)/h.T).exp()*(arb(l)*k).exp() for k in K_),acb(0)); T0=Th(acb(z),lam_)
    res=0
    i0=n
    for (j1,j) in ((n+2,n+2),(2*n,n+2),(n+2,2*n),(2*n,2*n),(2*n-2,n+4)):        # white rows y1=(i0,j1), columns y=(i0,j) on/above the centre
        x=(i0+1,j1+1); y=(i0,j); ex_,ey=f0.ex(*x,n),f0.ex(*y,n); ZL=line(-.25); s=acb(0)
        VZ=[]
        for p in ZL:
            v=h.th(-h.t+p-d(*x))
            for q,e in zip(h.A,ex_):
                if e: v=v*h.E(p-q)**(-e)
            VZ.append(v)
        for c,sg in ((.5,1),(0.,-1)):
            for p2 in line(c):
                w=h.th(h.t+p2+d(*y))
                for q,e in zip(h.A,ey):
                    if e: w=w*h.E(p2-q)**e
                for p,v in zip(ZL,VZ): s+=sg*v*w*Th(z+p2-p,lam_)/T0/h.E(p2-p)
        k=h.E(h.A[1]-h.A[0])/(h.th(h.t+d(i0+1,j1))*h.th(h.t+d(i0,j1+1))); val=abs(s)*(h.T/N)**2*abs(k)*(arb(lam_).exp()-1); res=max(res,float(val))
    return res
if __name__=='__main__':
    o=[]
    for n in (8,16,24,32): o.append(run(n,.7,40)); print("n",n,"max sampled entry of K_l P - I on the axis: %.2e"%o[-1],"| times e^{kappa n}: %.3f"%(o[-1]*np.exp(.1733*n)),flush=True)
