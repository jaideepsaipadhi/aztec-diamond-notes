"""Rotate the regular N-hexagon (3|N) by 120 deg: old (h,v,1)-edges become new (1,h,v). New (X',Y') = (y-x+N, 2N-1-x)."""
import numpy as np,pickle,itertools
from fractions import Fraction
def rot(wh,wv):
    H=[[None]*3 for _ in range(3)]; V=[[None]*3 for _ in range(3)]
    for X in range(3):
        for Y in range(3):
            x=(-Y-1)%3; y=(X+x)%3; H[X][Y]=wv[x][y]/wh[x][y]; V[X][Y]=1/wh[x][y]
    return H,V
def rotT(T):   # tentacle lifts: K'=Y-1, X'=K, Y'=X ; labels from strand coordinates
    return {'X':{i:T['K'][(-i)%3] for i in range(3)},'Y':{j:T['X'][(-j-1)%3] for j in range(3)},'K':{k:T['Y'][(k-1)%3]-1 for k in range(3)}}
def Z(H,V,N):
    M=[]
    for i in range(N):
        r={i:Fraction(1)}
        for x in range(2*N):
            n={}
            for y,v in r.items(): n[y]=n.get(y,0)+v*H[x%3][y%3]; n[y+1]=n.get(y+1,0)+v*V[x%3][y%3]
            r=n
        M.append([r.get(N+j,Fraction(0)) for j in range(N)])
    d=Fraction(1)
    for c in range(N):
        p=next(i for i in range(c,N) if M[i][c]!=0)
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d*=M[c][c]
        for i in range(c+1,N):
            f=M[i][c]/M[c][c]; M[i]=[a-f*b for a,b in zip(M[i],M[c])]
    return d
if __name__=='__main__':
    r=np.random.default_rng(5); F=lambda: [[Fraction(int(q),7) for q in l] for l in r.integers(3,20,(3,3))]
    H,V=F(),F(); H1,V1=rot(H,V); H2,V2=rot(H1,V1)
    for N in (3,6):
        W=[(x,y) for x in range(2*N) for y in range(max(0,x-N),min(N-1+x,2*N-1)+1)]; g=lambda A: np.prod([A[x%3][y%3] for x,y in W])
        print("N",N,"exact: Z = gauge*Z(rot):",Z(H,V,N)==g(H)*Z(H1,V1,N),"  rot twice:",Z(H1,V1,N)==g(H1)*Z(H2,V2,N))
