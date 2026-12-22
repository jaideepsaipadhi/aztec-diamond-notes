"""Exact step-law prediction from the transfer curve. Families: X_x <-> lam=0 at z=-prod_y wh[x]/prod_y wv[x]; Y_y <-> z=0, lam=prod_x wh[x][y];
K_k <-> z=inf, lam/z=prod_x wv[x][x-k]. All positions lifted to one interval (R1,R1+1)."""
import numpy as np,warnings; warnings.filterwarnings('ignore')
from unbfast import trace
def labelled(W):
    wh,wv=np.load(W+'.npy'); d,A=trace(wh,wv)
    seq=[(15,1),(18,1),(0,1),(1,-1),(17,-1),(16,1),(2,1),(3,1),(4,1),(5,1),(6,1),(7,1),(10,1),(11,-1),(8,-1),(9,1),(12,1),(13,1),(14,1)]
    pos=0; T={'X':{},'Y':{},'K':{}}; err=0
    tx=[-np.prod(wh[x])/np.prod(wv[x]) for x in range(3)]; ty=[np.prod(wh[:,y]) for y in range(3)]; tk=[np.prod([wv[x][(x-k)%3] for x in range(3)]) for k in range(3)]
    for i,s in seq:
        a=A[i]; pos+=s*a['I']; z,L=(a['b'],a['Lb']) if s>0 else (a['a'],a['La'])
        def put(F,t,v):
            nonlocal err
            r=[abs(v-q)/abs(q) for q in t]; j=int(np.argmin(r)); err=max(err,r[j]); assert j not in T[F],(F,j); T[F][j]=pos
        if np.isinf(z): put('K',tk,L[1])
        elif abs(z)<1e-12: put('Y',ty,L[1])
        elif min(abs(z-q) for q in d['zer'])<1e-9 and abs(L[1])<1e-3: put('X',tx,z)
    assert all(len(v)==3 for v in T.values()),T
    return T,pos,err
def e_rel(T,a,b,c):
    X,Y,K=(lambda i:T['X'][i%3]/2),(lambda i:T['Y'][i%3]/2),(lambda i:T['K'][i%3]/2)
    return sum(X(j)-Y(j) for j in range(c))+sum(.5+K(-i)-Y(i+c) for i in range(a))+sum(X(i+c)-K(i+1) for i in range(b))
