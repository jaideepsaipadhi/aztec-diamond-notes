import numpy as np
from fractions import Fraction as F
from region import *
import fastpmf
from rot import rot
def det(M):
    M=[r[:] for r in M]; d=F(1); n=len(M)
    for c in range(n):
        p=next((i for i in range(c,n) if M[i][c]!=0),None)
        if p is None: return F(0)
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d*=M[c][c]
        for i in range(c+1,n):
            f=M[i][c]/M[c][c]
            if f: M[i]=[a-f*b for a,b in zip(M[i],M[c])]
    return d
def inframe(R,N,r):   # region R expressed in frame r coordinates
    rng=range(-4,2*N+5); wi={old((X,Y),N,r):(X,Y) for X in rng for Y in rng}; bi={oldb((X,Y),N,r):(X,Y) for X in rng for Y in rng}
    return {wi[p] for p in R[0]},{bi[p] for p in R[1]}
N=6; H=hexa(N); print("hexagon maps to itself:",inframe(H,N,1)==H,inframe(H,N,2)==H)
g=np.random.default_rng(3); h,v=[[[F(int(q),5) for q in l] for l in g.integers(2,15,(3,3))] for _ in 'ab']
fr=[(h,v)]; fr.append(rot(*fr[0])); fr.append(rot(*fr[1]))
def test(R,name):
    z=[abs(det(lgv(inframe(R,N,r),*fr[r],F(1)))) for r in range(3)]; ok=z[0]!=0
    for r in range(2):
        q=F(1)
        for x,y in inframe(R,N,r)[0]: q*=fr[r][0][x%3][y%3]
        ok&= z[r]==q*z[r+1]
    print(name,"|W|=|B|",len(R[0])==len(R[1]),"Z>0 and agrees in all 3 frames exactly:",ok)
A=right(right(H,N,3),N,2,1); Bq=right(left(H,N,3,1),N,2,0,1); C=left(right(H,N,3),N,2,2,1); T=right(right(right(H,N,3),N,2,1),N,4,2)
for R,n in ((right(H,N,2),'right'),(right(H,N,2,1),'right, frame 1'),(left(H,N,2,2),'left, frame 2'),(A,'alternate'),(Bq,'adjacent B'),(C,'adjacent C'),(T,'three sides')): test(R,n)
wh,wv=np.load('hexs102.npy'); n=54
p=pmf(shift(right(hexa(n),n,20)),wh,wv,n,n); q=fastpmf.pmf(wh,wv,n,n,n,n-3,n-3,ends=[n+j+(j>=n-20) for j in range(n)])
print("N=54 right notch, general vs old solver:",min(abs(np.roll(p,k)-q).max() for k in range(243)))
