"""(S): on the curve {mu1=mu2} in the gas region of O_1 (O_2 by symmetry x->-x? both computed) lam=F_x(c0) < c+ = mu1 = mu2.  Prints max of lam-mu over the curve, for many shapes.
Also: on {lam>c+} inside the gas region, the distance of the position of the global maximum, and of the lower one, as ranges on the oval."""
import sys,numpy as np
from levels2 import Lev
CASES=[(.3,(1.5,1.5,1.)),(.4,(1.5,1.5,1.)),(.4,(2.,1.75,1.25)),(.4,(2.5,2.,1.5)),(.65,(1.5,1.5,1.)),(.5,(1.375,1.375,1.)),(.4,(4.,2.5,2.5)),(.4,(4.,4.,1.)),(.5,(3.,2.,2.)),(.8,(2.,2.,1.)),(.65,(3.,2.5,1.))]
for tau,a in CASES:
    try: S=Lev(tau,a)
    except Exception as e: print("RES tau",tau,"a",a,"no branch point / failed",repr(e)[:60]); continue
    a_=np.array(a); L=S.l[:,-1,:]; G=S.G[-1]; l0=S.l[:,S.jc,0]; g0=.5*(S.G[S.jc,0]-S.G[S.jc,0]); n=241; nx=L.shape[1]
    for j,sg in ((0,1),(1,-1)):
        A=np.full((n,n),np.nan); lamx=np.full((n,n),np.nan); hi=[];lo=[]
        for i1,p in enumerate(np.linspace(-1,1,n)):
            q=np.linspace(-1,1,n); X=np.stack([p*a[0]+0*q,q*a[1],-p*a[0]-q*a[1]],1); ok=abs(X[:,2])<a[2]; f=sg*G+X@L; mx=(f>np.roll(f,1,1))&(f>=np.roll(f,-1,1)); two=(mx.sum(1)==2)&ok
            for t in np.where(two)[0]:
                pos=np.where(mx[t])[0]; v=f[t,pos]; A[i1,t]=v[1]-v[0]; lamx[i1,t]=X[t]@l0-v.min()
                if lamx[i1,t]>0: hi.append(pos[v.argmax()]/nx); lo.append(pos[v.argmin()]/nx)
        # curve: |mu1-mu2| small, relative to the local step
        B=np.isfinite(A)&(abs(A)<.03); v=lamx[B]; r=lambda z:"-" if not z else "%d pts, circular mean %.2f, max deviation %.2f"%(len(z),(m:=np.angle(np.exp(2j*np.pi*np.array(z)).mean())/2/np.pi%1),abs((np.array(z)-m+.5)%1-.5).max())
        print("RES tau",tau,"a",a,"oval",j+1,"gas pts",int(np.isfinite(A).sum()),"on the curve",int(B.sum()),"max(lam-mu) %.3f"%(v.max() if len(v) else np.nan),"| global max pos:",r(hi),"| lower max pos:",r(lo),flush=True)
