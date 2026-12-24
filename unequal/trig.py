# limit model f(u) = sin(3 pi u) + x1 cos(2 pi u) + x2 sin(2 pi u) on u in [0,2): cusps of the gas region and the cusp gap
import numpy as np
n=6000; u=np.arange(n)*2/n+1e-4; h=2/n
F=np.sin(3*np.pi*u); l=np.stack([np.cos(2*np.pi*u),np.sin(2*np.pi*u)],1)
d=lambda f,k=1: f if k==0 else d((np.roll(f,-1,0)-np.roll(f,1,0))/(2*h),k-1)
X=np.array([np.linalg.solve(np.stack([d(l)[i],d(l,2)[i]]),[-d(F)[i],-d(F,2)[i]]) for i in range(n)])
sp=np.linalg.norm(d(X),axis=1); cus=[i for i in range(n) if sp[i]<sp[i-1] and sp[i]<sp[(i+1)%n] and sp[i]<.3*np.median(sp)]
for i in cus:
    G=F+l@X[i]; dd=np.roll(G,-1)-G; mn=np.where((np.roll(dd,1)<0)&(dd>=0))[0]; mx=np.where((np.roll(dd,1)>0)&(dd<=0))[0]
    dist=lambda j:min(abs(j-i),n-abs(j-i))
    if dist(min(mn,key=dist))<dist(min(mx,key=dist)): print("cusp u=%.4f x=(%.4f,%.4f) |x|=%.4f gap %.6f"%(u[i],*X[i],np.linalg.norm(X[i]),G[i]-G[[j for j in mn if dist(j)>20]].min()))
