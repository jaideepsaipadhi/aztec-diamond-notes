# Is there an exact local coupling between hexagons of different sizes (as domino shuffling for the Aztec diamond)?
# Test: edge probabilities of (A1,A2,A3) at t against (A1',A2',A3') at t+k/6, after a translation d. Count white vertices whose three
# edge probabilities agree to 1e-10. Shuffling-type coupling => a large, structured set agrees exactly.
import sys, itertools, numpy as np
sys.argv=['x','0.5']
from hexdd import *
def P(A,t,tau=.5):
    X=Hex(Hx(tau,t),A); n=len(X.W); K=np.zeros((n,len(X.B))); K[X.r,X.c]=X.v; Ki=np.linalg.inv(K)
    out={}
    for r,c,v in zip(X.r,X.c,X.v):
        w=tuple(X.W[r].tolist()); b=tuple(X.B[c].tolist()); out[(w,tuple(np.subtract(b,w)))]=v*Ki[c,r]
    return out
A=(3,3,3); t=.1; base=P(A,t)
for A2 in ((4,3,3),(3,4,3),(4,4,3),(4,4,4)):
    best=[]
    for k in range(6):
        Q=P(A2,(t+k/6)%1)
        for d in itertools.product(range(-1,2),repeat=3):
            if sum(d)!=0: continue
            m=sum(1 for (w,e),p in base.items() if (tuple(np.add(w,d)),e) in Q and abs(Q[(tuple(np.add(w,d)),e)]-p)<1e-10)
            best.append((m,k,d))
    best.sort(reverse=True); print("from",A,"to",A2,"| edges",len(base),"| best matches (count, k in t+k/6, shift):",best[:3],flush=True)
