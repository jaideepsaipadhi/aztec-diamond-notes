# At cusps of the gas region boundary: is <l(theta_c) - l(theta'), w> negative (=> contradiction) or positive, w = direction into G at the tip?
from hex_order import *
import numpy as np
for tau in (.3,.5):
  for a in ((1,1,1),(1,.9,.85)):
    P=[E2(p,tau) for p in ang]; Q=[E2(p+1,tau) for p in ang]; F=sum(s*ai*(p-q) for ai,p,q,s in zip(a,P,Q,(1,-1,1)))
    L=[E(p,tau) for p in ang]; l=np.stack([L[0]-L[2],L[1]-L[2]],1); h=2/len(F)
    d=lambda f,k=1: f if k==0 else d((np.roll(f,-1,0)-np.roll(f,1,0))/(2*h),k-1)
    F1,F2=d(F),d(F,2); l1,l2=d(l),d(l,2)
    X=np.array([np.linalg.solve(np.stack([l1[i],l2[i]]),[-F1[i],-F2[i]]) for i in range(len(F))])
    sp=np.linalg.norm(d(X),axis=1); cus=[i for i in range(len(F)) if sp[i]<sp[i-1] and sp[i]<sp[(i+1)%len(F)] and sp[i]<.3*np.median(sp)]
    out=[]
    for i in cus:
        w=d(X,2)[i]; w=w/np.linalg.norm(w); xc=X[i]
        # inside G? test the point xc + 1e-2 w : count critical points
        def ncrit(x):
            G=F+l@x; dd=np.roll(G,-1)-G; return int(((np.roll(dd,1)>0)&(dd<=0)).sum())
        if ncrit(xc+.01*w)!=3: w=-w
        val=((l[i]-l)@w); others=np.r_[val[:max(i-60,0)],val[i+60:]] if True else val
        out.append((ncrit(xc+.01*w),round(float(others.min()),4),round(float(others.max()),4)))
    print("tau",tau,"a",a,"cusps",len(cus),"(maxima in G at tip, min/max over theta' of <l(th_c)-l(th'),w>):",out)
print("--- triple type at each cusp: is the middle critical point (nearest theta_c) a max?")
for tau in (.3,):
  for a in ((1,1,1),):
    P=[E2(p,tau) for p in ang]; Q=[E2(p+1,tau) for p in ang]; F=sum(s*ai*(p-q) for ai,p,q,s in zip(a,P,Q,(1,-1,1)))
    L=[E(p,tau) for p in ang]; l=np.stack([L[0]-L[2],L[1]-L[2]],1); h=2/len(F)
    d=lambda f,k=1: f if k==0 else d((np.roll(f,-1,0)-np.roll(f,1,0))/(2*h),k-1)
    F1,F2=d(F),d(F,2); l1,l2=d(l),d(l,2)
    X=np.array([np.linalg.solve(np.stack([l1[i],l2[i]]),[-F1[i],-F2[i]]) for i in range(len(F))])
    sp=np.linalg.norm(d(X),axis=1); cus=[i for i in range(len(F)) if sp[i]<sp[i-1] and sp[i]<sp[(i+1)%len(F)] and sp[i]<.3*np.median(sp)]
    for i in cus:
        w=d(X,2)[i]; w=w/np.linalg.norm(w)
        for sgn in (1,-1):
            x=X[i]+.02*sgn*w; G=F+l@x; dd=np.roll(G,-1)-G; mx=np.where((np.roll(dd,1)>0)&(dd<=0))[0]; mn=np.where((np.roll(dd,1)<0)&(dd>=0))[0]
            if len(mx)==3: break
        dist=lambda j:min(abs(j-i),len(F)-abs(j-i)); allc=sorted([(dist(j),'max') for j in mx]+[(dist(j),'min') for j in mn])
        print("cusp at index",i,"sign of <l(th_c)-l(th'),w>:", "neg" if ((l[i]-l)@(sgn*w)).min()<-1e-6 else "pos", "| nearest three critical points:",[t for _,t in allc[:3]])
