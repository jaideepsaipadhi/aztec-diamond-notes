"""Random shapes: condition (W) (largest value over chords inside the gas region) against the number of sign changes of F."""
from onegas_weight2 import *
import time
rng=np.random.default_rng(7); t0=time.time(); R=[]
while time.time()-t0<240:
    tau=rng.uniform(.2,1.); s=np.sort(rng.uniform(1-.9*np.exp(-1.2*tau),1,2)); a=(1.,float(s[1]),float(s[0]))
    F,l,D=tab(a,tau); f=F; mx=f[(f>np.roll(f,1))&(f>=np.roll(f,-1))]; sc=int(((F>0)!=(np.roll(F,1)>0)).sum())
    if len(mx)<3 or mx.min()<-.3: continue
    w,tot,cnt,_=go(a,tau,rng); R.append((sc,mx.min(),w[0] if w else -9,tau,a))
A=[r for r in R if r[0]==6]; B=[r for r in R if r[0]==2]
print("six sign changes: %d shapes, largest value %.2e at tau %.2f a %s (lowest max %.3f)"%((len(A),)+max((r[2],r[3],np.round(r[4],3),r[1]) for r in A)[:4]) if A else "none")
print("two sign changes (three maxima): %d shapes, violated in %d; smallest value %.2e; the shapes without violation have lowest max"%(len(B),sum(r[2]>0 for r in B),min(r[2] for r in B)),[round(r[1],4) for r in B if r[2]<=0]) if B else None
