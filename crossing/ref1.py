"""Referee test 1. Exponent condition for a repair of Step 1:  for X1,X2 in the gas facet,
E(X1,X2) = m_hi(X1) - M_lo(X2) + min_{A1}(Lam_X2 - Lam_X1) < 0  (chain b -> X1 -> X2 -> w through the facet is exponentially negligible)."""
import numpy as np
from fock import *
from hx import lam
from aztec import P
u=np.arange(1200)/1200
def crit(L):
    d=np.r_[L[1:],L[0]]-L; s=np.sign(d); k=[i for i in range(len(L)) if s[i-1]!=s[i]]; mx=[L[i] for i in k if s[i-1]>0]; mn=[L[i] for i in k if s[i-1]<0]; return mx,mn
def facet(f,N=41):
    B=[np.log(abs(f.E(x,u+.5j*f.T))) for x in (f.a,f.b,f.g,f.b2)]; o=[]
    for X in np.linspace(.02,.98,N):
        for Y in np.linspace(.02,.98,N):
            L=X*B[0]-Y*B[1]+(1-X)*B[2]-(1-Y)*B[3]; mx,mn=crit(L)
            if len(mx)==2: o.append((X,Y,L,max(mn),min(mx)))
    return o
if __name__=='__main__':
    rng=np.random.default_rng(3)
    for nm,f in [('sym .5',F(.5,(0,.25,.5,.75),0)),('sym .3',F(.3,(0,.25,.5,.75),0)),('gen',F(*P['gen']))]+[('rand%d'%i,None) for i in range(6)]:
        if f is None:
            while 1:
                a=np.sort(rng.random(4)); a-=a[0]
                if min(np.diff(np.r_[a,1]))>.08: break
            f=F(rng.uniform(.25,.8),tuple(a),0.)
        O=facet(f)
        if len(O)<3: print(nm,"facet too small"); continue
        A=np.array([o[2] for o in O]); mh=np.array([o[3] for o in O]); Ml=np.array([o[4] for o in O]); worst=-9; bad=0
        for i in range(len(O)):
            E=mh[i]-Ml+(A-A[i]).min(1); bad+=(E>=0).sum(); worst=max(worst,E.max())
        print(nm,"angles",np.round((f.a,f.b,f.g,f.b2),2),"T %.2f"%f.T,"facet points",len(O),"pairs with E>=0:",bad,"of",len(O)**2,"max E %.5f"%worst,flush=True)
