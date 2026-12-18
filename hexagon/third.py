import numpy as np, sys
import hex_lgv as H
from flint import ctx
rng=np.random.default_rng(77); wh=np.exp(rng.normal(0,.5,(3,3))); wv=np.exp(rng.normal(0,.5,(3,3))); np.save('hexw3.npy',np.array([wh,wv]))
def off(a,b,c):
    ctx.prec=max(2000,40*(a+b+c)); X0=(b+c)//2; Y0=(a+c)//2
    bm=lambda x0,y0: float(H.mean_occ(a,b,c,wh,wv,lambda X,Y: sum(1 for i in range(3) for j in range(3) if X==x0+i and Y<y0+j)).mid())/9
    h=bm(X0,Y0); dx=bm(X0+3,Y0)-h; dy=bm(X0,Y0+3)-h
    return h,dx,dy
for abc in [(48,48,48),(51,51,51),(54,54,54),(57,57,57),(54,48,48),(57,48,48),(60,48,48),(48,51,48),(48,54,48),(48,48,51),(48,48,54)]:
    h,dx,dy=off(*abc); print(abc,"h %.6f dx3 %.6f dy3 %.6f"%(h,dx,dy),flush=True)
