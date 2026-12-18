import numpy as np, sys
import hex_lgv as H
from flint import ctx
wh,wv=np.load('hexw2.npy'); ctx.prec=5000; b=c=60
for a in range(45,79,3):
    X0=(b+c)//2; Y0=(a+c)//2
    blk=[(X0+i,Y0+j) for i in range(3) for j in range(3)]
    h=float(H.mean_occ(a,b,c,wh,wv,lambda X,Y: sum(1 for (p,q) in blk if X==p and Y<q)).mid())/9
    print(a, "%.6f"%h, "offset %.6f"%((h-(-(X0+1)/3+2*(Y0+1)/3))%1), flush=True)
