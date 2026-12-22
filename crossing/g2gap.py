import numpy as np
from genus2 import *
import itertools
def gapmap(f,j,N=61):
    u=f.c[j]+f.r[j]*np.exp(2j*np.pi*np.arange(500)/500); L=[np.log(np.abs(f.E(x,u))) for x in f.ang]; o=[]
    for X in np.linspace(.02,.98,N):
        for Y in np.linspace(.02,.98,N):
            q=X*L[0]-Y*L[1]+(1-X)*L[2]-(1-Y)*L[3]; d=np.sign(np.r_[q[1:],q[0]]-q); k=[i for i in range(500) if d[i-1]!=d[i]]
            if len(k)==4: mx=[q[i] for i in k if d[i-1]>0]; mn=[q[i] for i in k if d[i-1]<0]; o.append((min(mx)-max(mn),X,Y))
    return sorted(o,reverse=True)
if __name__=='__main__':
    f=F2(**PAR,L=5)
    for j,ct in ((0,(.24,.44)),(1,(.57,.725))):
        o=gapmap(f,j); near=min(o,key=lambda t:abs(t[1]-ct[0])+abs(t[2]-ct[1])); print("facet",j,"test face gap %.4f"%near[0],"best gap %.4f at (%.2f,%.2f)"%o[0],"-> n*gap at n=64: %.2f"%(64*near[0]))
    import fock; from hx import lam
    g=fock.F(.5,(0.,.25,.5,.75),.1); u=np.arange(2000)/2000+.25j; q=lam(g,(.5,-.5,.5,-.5))(u); print("genus-1 tests, centre gap %.4f, n*gap at 64: %.1f"%(q.max()-q.min(),64*(q.max()-q.min())))
    # search curves with big facets
    rng=np.random.default_rng(2); best=[]
    for _ in range(60):
        r=rng.uniform(.45,.8,2); c=(complex(-rng.uniform(.75,1.4),r[0]+rng.uniform(.12,.6)),complex(rng.uniform(.75,1.4),r[1]+rng.uniform(.12,.6)))
        if abs(c[0]-c[1])<r.sum()+.15: continue
        ang=(-rng.uniform(1.2,4),-rng.uniform(.0,.8),rng.uniform(.0,.8)+.05,rng.uniform(1.2,4)); f=F2(c,tuple(r),ang,(.1,.27),L=4); G=[gapmap(f,j,17) for j in (0,1)]
        if G[0] and G[1]: best.append((min(G[0][0][0],G[1][0][0]),c,tuple(r),ang,G[0][0],G[1][0]))
    best.sort(key=lambda t:-t[0]); [print("%.4f"%b[0],[np.round(x,3).tolist() if not isinstance(x,complex) else x for x in b[1]],np.round(b[2],3),np.round(b[3],3),np.round(b[4],3),np.round(b[5],3)) for b in best[:4]]
