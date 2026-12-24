"""Exact check: law of the height at the faces that a shuffling step does not change, size n-1 (weights after urban renewal) against size n. Random weights. The colours of the vertices are exchanged by a step: the sign convention flips."""
import sys,numpy as np; sys.path.insert(0,'../code'); import genshuffle as G
rng=np.random.default_rng(1)
def chf(n,w,face,x,flip):   # E exp(i x h/4) , h = height of face from the left, along the row, h outside = boundary staircase
    V=sorted(G.verts(n)); B=[v for v in V if (v[0]+v[1])%2==0]; W=[v for v in V if (v[0]+v[1])%2]; bi={v:i for i,v in enumerate(B)}; wi={v:i for i,v in enumerate(W)}; K=np.zeros((len(B),len(W)),complex); K1=K.copy(); X,Y=face; det=0
    for (p,q),v in w.items():
        p,q=sorted((p,q)); s=1 if q[0]==p[0]+1 else (-1)**p[0]; b,wh=(p,q) if p in bi else (q,p); f=1
        if q[0]==p[0] and p[1]==Y and p[0]<=X: f=np.exp(1j*x*(-(1 if (p[0]+Y)%2==0 else -1))*flip)     # crossing contributes s(1-4M)/4
        K[bi[b],wi[wh]]=s*v; K1[bi[b],wi[wh]]=s*v*f
    return np.linalg.det(K1)/np.linalg.det(K)
xs=np.linspace(.3,3.,5); worst=0; ctrl=[]
for n in (4,6,7):
    w={e:float(np.exp(.7*rng.normal())) for e in G.edges_of(n)}; w1=G.descend(n,w); act=set(G.active_faces(n))
    for f in [(x,y) for x in range(-2,3) for y in range(-2,3)]:
        a=np.array([chf(n,w,f,x,1) for x in xs]); b=np.array([chf(n-1,w1,f,x,-1) for x in xs])
        # deterministic part: h differs by a constant c (boundary), i.e. a = b e^{i x c}, c integer or half-integer for the raw count
        best=min(abs(a-b*np.exp(1j*xs*c/2)).max() for c in range(-2*n,2*n+1))
        if f in act: ctrl.append(best)
        else: worst=max(worst,best)
print("faces not changed by the step: max difference of the characteristic functions %.1e; changed faces (control): min %.1e, median %.1e"%(worst,min(ctrl),np.median(ctrl)))
