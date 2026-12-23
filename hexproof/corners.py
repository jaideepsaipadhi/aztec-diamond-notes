"""3x3 matrix of K^-1 between corner classes of the hexagon. Black vertices next to a side of degree-two whites are proportional etc. Sides: whites with n_i=-N (3 sides), blacks with n_i=N (3 sides). Which K^-1 columns/rows become proportional in the bulk?"""
import numpy as np
from hexinv import *
N=6; h=Hx(.4,.13); B,W=region(N); K=Kmat(h,N,B,W); G=np.linalg.inv(K); d=lambda n:sum(n)
bulkB=[r for r,b in enumerate(B) if max(map(abs,b))<=N-2]; bulkW=[c for c,w in enumerate(W) if max(map(abs,w))<=N-2]
deg=lambda r:(abs(K[:,r])>0).sum()
print("degree-2 blacks:",sorted({(i,b[i]) for r,b in enumerate(B) if deg(r)==2 for i in range(3) if b[i]==N}),"degree-2 whites:",sorted({(i,w[i]) for r,w in enumerate(W) if (abs(K[r])>0).sum()==2 for i in range(3) if w[i]==-N}))
for i in range(3):
    for val,name in ((-N+1,'black n_i=-N+1'),(N,'black n_i=N')):
        R=[r for r,b in enumerate(B) if b[i]==val]; M=G[np.ix_(R,bulkW)]; s=np.linalg.svd(M/np.linalg.norm(M,axis=1)[:,None],compute_uv=False); print(name,i,len(R),"second/first singular value %.1e"%(s[1]/s[0]))
    for val,name in ((N-1,'white n_i=N-1'),(-N,'white n_i=-N')):
        C=[c for c,w in enumerate(W) if w[i]==val]; M=G[np.ix_(bulkB,C)].T; s=np.linalg.svd(M/np.linalg.norm(M,axis=1)[:,None],compute_uv=False); print(name,i,len(C),"second/first %.1e"%(s[1]/s[0]))
