import numpy as np, sys
import hex_lgv as H
from flint import ctx
sig=float(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed)
wh=np.exp(rng.normal(0,sig,(3,3))); wv=np.exp(rng.normal(0,sig,(3,3)))
N=60; ctx.prec=3000
def Hm(x0,y0):
    blk=[(x0+i,y0+j) for i in range(3) for j in range(3)]
    return float(H.mean_occ(N,N,N,wh,wv,lambda X,Y: sum(1 for (a,b) in blk if X==a and Y<b)).mid())/9
c=Hm(60,60); dx=Hm(63,60)-c; dy=Hm(60,63)-c; dx2=Hm(66,60)-Hm(63,60)
print(sig,seed,"centre %.6f  dx3 %.6f dy3 %.6f dx3' %.6f"%(c,dx,dy,dx2))
np.save(f'w_{sig}_{seed}.npy',np.array([wh,wv]))
