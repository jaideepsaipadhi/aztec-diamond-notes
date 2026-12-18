import numpy as np, sys
import hex_lgv as H
from flint import ctx
wh,wv=np.load('hexw2.npy'); ctx.prec=5000
for a,b,c in [(72,60,60),(84,60,60),(96,60,60),(60,60,78),(60,60,96)]:
    X0=(b+c)//2; Y0=(a+c)//2
    def bm(x0,y0):
        blk=[(x0+i,y0+j) for i in range(3) for j in range(3)]
        return float(H.mean_occ(a,b,c,wh,wv,lambda X,Y: sum(1 for (p,q) in blk if X==p and Y<q)).mid())/9
    h=bm(X0,Y0); print((a,b,c),"h %.5f dx3 %.5f dy3 %.5f"%(h,bm(X0+3,Y0)-h,bm(X0,Y0+3)-h),flush=True)
