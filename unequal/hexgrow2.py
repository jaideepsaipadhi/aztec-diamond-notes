# Mean height function (exact) on faces; compare h1(f)-h1(f0) with h2(f+d)-h2(f0+d) across sizes and t shifts.
import sys, itertools, collections, numpy as np
sys.argv=['x','0.5']
from hexdd import *
I3=np.eye(3,dtype=int)
def H(A,t,tau=.5):
    X=Hex(Hx(tau,t),A); n=len(X.W); K=np.zeros((n,len(X.B))); K[X.r,X.c]=X.v; Ki=np.linalg.inv(K)
    nb=collections.defaultdict(list)
    for r,c,v in zip(X.r,X.c,X.v):
        w=np.array(X.W[r]); b=np.array(X.B[c]); dd=b-w; i,j=[k for k in range(3) if dd[k]==1]
        if (i,j) not in ((0,1),(1,2),(2,0)): i,j=j,i
        f=tuple(w+I3[i]); g=tuple(w+I3[j]); p=v*Ki[c,r]-1/3
        nb[f].append((g,p)); nb[g].append((f,-p))
    f0=(0,0,0); h={f0:0.}; Q=[f0]; bad=0
    while Q:
        f=Q.pop()
        for g,p in nb[f]:
            if g not in h: h[g]=h[f]+p; Q.append(g)
            elif abs(h[g]-h[f]-p)>1e-9: bad+=1
    return h,bad
h1,b1=H((3,3,3),.1); print("faces",len(h1),"inconsistent cycles",b1)
for A2 in ((4,3,3),(4,4,3),(4,4,4),(3,3,4)):
    res=[]
    for k in range(6):
        h2,b2=H(A2,(.1+k/6)%1)
        for d in itertools.product(range(-2,3),repeat=3):
            if sum(d)!=0: continue
            g0=tuple(np.add((0,0,0),d))
            if g0 not in h2: continue
            for s in (1,-1):
                m=sum(1 for f,v in h1.items() if tuple(np.add(f,d)) in h2 and abs(s*(h2[tuple(np.add(f,d))]-h2[g0])-v)<1e-9)
                res.append((m,k,d,s))
    res.sort(reverse=True); print("to",A2,"best (faces matching, k, shift, sign):",res[:3],flush=True)
print("continuous scan of t'")
for A2 in ((4,3,3),(4,4,4)):
    best=(0,)
    for tp in np.linspace(0,1,601)[:-1]:
        h2,_=H(A2,tp)
        for d in itertools.product(range(-2,3),repeat=3):
            if sum(d)!=0: continue
            g0=tuple(np.add((0,0,0),d))
            if g0 not in h2: continue
            for s in (1,-1):
                err=[abs(s*(h2[tuple(np.add(f,d))]-h2[g0])-v) for f,v in h1.items() if tuple(np.add(f,d)) in h2 and f!=(0,0,0)]
                m=sum(e<2e-3 for e in err)
                if m>best[0]: best=(m,round(tp,4),d,s,len(err))
    print("to",A2,"best near-match (faces within 2e-3, t', shift, sign, of):",best,flush=True)
