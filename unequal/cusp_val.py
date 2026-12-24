from hex_order import *
import numpy as np
for tau in (.3,.5,.8):
  for a in ((1,1,1),(1,.9,.85),(1,1.1,.9)):
    P=[E2(p,tau) for p in ang]; Q=[E2(p+1,tau) for p in ang]; F=sum(s*ai*(p-q) for ai,p,q,s in zip(a,P,Q,(1,-1,1)))
    if int((np.sign(F)!=np.sign(np.roll(F,1))).sum())!=6: continue
    L=[E(p,tau) for p in ang]; l=np.stack([L[0]-L[2],L[1]-L[2]],1); n=len(F); h=2/n
    d=lambda f,k=1: f if k==0 else d((np.roll(f,-1,0)-np.roll(f,1,0))/(2*h),k-1)
    F1,F2=d(F),d(F,2); l1,l2=d(l),d(l,2)
    X=np.array([np.linalg.solve(np.stack([l1[i],l2[i]]),[-F1[i],-F2[i]]) for i in range(n)])
    sp=np.linalg.norm(d(X),axis=1); cus=[i for i in range(n) if sp[i]<sp[i-1] and sp[i]<sp[(i+1)%n] and sp[i]<.3*np.median(sp)]
    res=[]
    for i in cus:
        G=F+l@X[i]; dd=np.roll(G,-1)-G; mx=np.where((np.roll(dd,1)>0)&(dd<=0))[0]; mn=np.where((np.roll(dd,1)<0)&(dd>=0))[0]
        dist=lambda j:min(abs(j-i),n-abs(j-i))
        g=G[i]
        if dist(min(mn,key=dist))<dist(min(mx,key=dist)):   # degenerate min at theta_c
            other=[j for j in mn if dist(j)>20]; res.append(("min",round(float(g-G[other].min()),5),round(float(min(dist(j) for j in other))*h,3)))
        else:
            other=[j for j in mx if dist(j)>20]; res.append(("max",round(float(G[other].max()-g),5),round(float(min(dist(j) for j in other))*h,3)))
    print("tau",tau,"a",a,"(type, degenerate minus other (should be >=0), distance of other to theta_c):",res)
