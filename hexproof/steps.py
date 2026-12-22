"""Checks of the steps in the proof for the plain hexagon."""
import numpy as np
from hexinv import *
from hp_hex import HP,kmat,approx,ctx,arb,acb,acb_mat,mx
al=AL
def F(h,n,u,N=1.): return sum(s_[k]*N*(np.log(abs(h.Eh(al[k],u)))-np.log(abs(h.Eh(al[k]+1,u))))+n[k]*np.log(abs(h.E(al[k],u))) for k in range(3))
print("(a) levels on the cut x(1,-1,0): F=0 on Re u=1/3 ; F=Lc on Re u=-1/6 independent of x, <= -M")
for tau in (.2,.45,1.,2.,4.):
    h=Hx(tau,0.); v=1j*np.linspace(1e-3,tau/2,3001); M=F(h,(0,0,0),al[0]+v)[-1]
    print("  tau",tau,"max|F(1/3+iv)| %.1e"%max(abs(F(h,(x,-x,0),1/3+v)).max() for x in (0,.3,.7,1.)),"x-dependence on Re=-1/6: %.1e"%max(abs(F(h,(x,-x,0),-1/6+v)-F(h,(0,0,0),-1/6+v)).max() for x in (.3,1.)),"max F there + M: %.1e"%(F(h,(0,0,0),-1/6+v).max()+M))
print("(b) same-ray gap g(s)=min zeta - max eta, concave in s, so only s=0 and s=1/2 matter")
for tau in (.1,.2,.3,.45,.6,1.,1.3,1.6,1.8,2.):
    h=Hx(tau,0.); v=1j*np.linspace(1e-4,tau/2,8001); g=[]
    for s in (0,.25,.5): c=(-s,-s,2*s); g.append(min(F(h,c,al[0]+v).min(),F(h,c,al[1]+1+v).min())-max(F(h,c,al[0]+1+v).max(),F(h,c,al[1]+v).max()))
    print("  tau",tau,"g(0),g(1/4),g(1/2): %.4f %.4f %.4f"%tuple(g))
print("(c) E=KP-1 at lambda=0, junction at the centre. Rows sit on three rays; table: same ray / different rays, by distance")
for tau in (.3,.45):
    for N in (6,9):
        ctx.prec=400; h=HP(tau,.1); B,W=region(N); E=kmat(h,N,B,W)*approx(h,N,B,W,[(0,0,0)]); A=np.array([[abs(complex(E[i,j].mid())) if i!=j else abs(complex((E[i,j]-1).mid())) for j in range(len(W))] for i in range(len(W))]); rows=[i for i in range(len(W)) if A[i].max()>1e-25]
        ray=lambda w:int(np.argmax(w)); m=lambda w:max(w)
        print("  tau",tau,"N",N,"nonzero rows",len(rows),"of",len(W)); 
        ds={}
        for i in rows:
            for j in rows:
                key=(ray(W[i])==ray(W[j]),m(W[i])//2,m(W[j])//2); ds[key]=max(ds.get(key,0),A[i,j])
        for same in (True,False): print("    ","same ray " if same else "different",{(a*2,b*2):"%.0e"%v for (q,a,b),v in sorted(ds.items()) if q==same})
