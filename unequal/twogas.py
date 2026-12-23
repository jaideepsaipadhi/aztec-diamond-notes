"""Exact edge probabilities compared with the gas pattern (from the centre of a regular hexagon). dev(w)=max over the 3 edges at w of |P-P_gas|. Map of log10 dev along the long axis x(1,-1,0) and over the hexagon."""
from blind import Hx,AL
import numpy as np,sys
def build(h,A):
    n=np.arange(-max(A)-1,max(A)+2); a,b=np.meshgrid(n,n,indexing='ij'); f=lambda s,lo,hi:np.array([(x,y,s-x-y) for x,y in zip(a.ravel(),b.ravel()) if all(-A[k]+lo<=v<=A[k]+hi for k,v in enumerate((x,y,s-x-y)))])
    W=f(-1,0,-1); B=f(1,1,0); ib={tuple(x):i for i,x in enumerate(B)}; K=np.zeros((len(W),len(B))); I=-np.ones((len(W),3),int); d=lambda n:float(np.dot(n,AL))
    th={}; T=lambda k:th.setdefault(round(6*d(k))%6 if False else tuple(k),h.th(h.t+d(k)))
    for r,w in enumerate(W):
        for e,(i,j) in enumerate(((0,1),(1,2),(2,0))):
            b_=w.copy(); b_[i]+=1; b_[j]+=1; k=ib.get(tuple(b_))
            if k is not None: g=w.copy(); g[i]+=1; q=w.copy(); q[j]+=1; K[r,k]=h.E(AL[i],AL[j])/(T(g)*T(q)); I[r,e]=k
    return W,B,K,I
def probs(h,A):
    W,B,K,I=build(h,A); G=np.linalg.inv(K); P=np.array([[K[r,k]*G[k,r] if k>=0 else 0. for k in I[r]] for r in range(len(W))]); return W,P
cls=lambda w:int(w[1]+2*w[2])%3
if __name__=='__main__':
    tau=float(sys.argv[1]); h=Hx(tau,.1); W,P=probs(h,(13,)*3); gas={}
    for w,p in zip(W,P):
        if max(abs(w))<=2: gas.setdefault(cls(w),p)
    for L in [tuple(map(int,s.split(','))) for s in sys.argv[2:]]:
        A=((L[1]+L[2])//2,(L[0]+L[2])//2,(L[0]+L[1])//2); W,P=probs(h,A); dev=np.array([abs(p-gas[cls(w)]).max() for w,p in zip(W,P)]); D={tuple(w):v for w,v in zip(W,dev)}
        print("RES tau",tau,"sides",L,"dev along (m,-m-1,0):"," ".join("%d:%.0e"%(m,D[(m,-m-1,0)]) for m in range(-min(A),min(A),max(1,min(A)//10)) if (m,-m-1,0) in D))
        print("RES   local minima of dev:",[(tuple(int(z) for z in w),"%.0e"%v) for w,v in zip(W,dev) if v<.02 and all(D.get(tuple(w+np.array(s)*c),9)>=v for c in (1,2,3) for s in ((1,-1,0),(-1,1,0),(0,1,-1),(0,-1,1),(1,0,-1),(-1,0,1)))][:8],"faces with dev<.003: %d of %d"%((dev<.003).sum(),len(dev)),flush=True)
