from hex_order import *
import numpy as np
for tau in (.8,1.,1.2,1.4,1.6,1.8,2.0,2.3):
    P=[E2(p,tau) for p in ang]; Q=[E2(p+1,tau) for p in ang]; F=sum(s*(p-q) for p,q,s in zip(P,Q,(1,-1,1)))
    sc=int((np.sign(F)!=np.sign(np.roll(F,1))).sum())
    L=[E(p,tau) for p in ang]; l=np.stack([L[0]-L[2],L[1]-L[2]],1); n=len(F); h=2/n
    d=lambda f,k=1: f if k==0 else d((np.roll(f,-1,0)-np.roll(f,1,0))/(2*h),k-1)
    X=np.array([np.linalg.solve(np.stack([d(l)[i],d(l,2)[i]]),[-d(F)[i],-d(F,2)[i]]) for i in range(n)])
    sp=np.linalg.norm(d(X),axis=1); cus=[i for i in range(n) if sp[i]<sp[i-1] and sp[i]<sp[(i+1)%n] and sp[i]<.3*np.median(sp)]
    gaps=[]
    for i in cus:
        G=F+l@X[i]; dd=np.roll(G,-1)-G; mn=np.where((np.roll(dd,1)<0)&(dd>=0))[0]; mx=np.where((np.roll(dd,1)>0)&(dd<=0))[0]
        dist=lambda j:min(abs(j-i),n-abs(j-i))
        if dist(min(mn,key=dist))<dist(min(mx,key=dist)): gaps.append(G[i]-G[[j for j in mn if dist(j)>20]].min())
    mF=F.max(); print("tau",tau,"sign changes",sc,"max F %.3e"%mF,"cusp gap %.3e"%min(gaps) if gaps else "-", "ratio %.2f"%(min(gaps)/(2*mF)) if gaps else "")
