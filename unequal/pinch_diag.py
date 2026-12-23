"""After the failure: what the two-gas law (accurate in all 12 cases) says about d=K1-K2: weights exp(-(q/4)(d+2H)^2) times theta sums, against weight(j) of pinch.md."""
import sys; sys.argv=['x']; import numpy as np
from g2pred import full; from pinch import T
for tau,n,ms in ((.4,12,(16,18,20,22,24)),(.4,16,(24,26,28,30)),(.5,20,(28,30,32,34,36)),(.5,28,(44,46,48))):
    for m in ms:
        a=((n+m)/2,(n+m)/2,float(n)); w,th,F_,d2,e1=T(a,tau)
        try: r=full(tau,a)
        except Exception as e: print("RES tau",tau,(n,n,m),"no branch point, F(th) %.2f"%F_); continue
        q,H=r['q'],r['H']; d=np.arange(-9,10); D=-np.round(2*H)+d; g=np.exp(-q/4*(D+2*H)**2); k=np.argsort(-g)[:4]; print("RES tau",tau,(n,n,m),"F(th) %.2f"%F_,"q %.3f 2H %.4f c0 %s"%(q,2*H,r['c0'][0]),"| two-gas weights of d:"," ".join("%d:%.3f"%(D[i],g[i]/g.sum()) for i in sorted(k)),"| pinch j:",np.round(w[:4]/w.sum(),3))
