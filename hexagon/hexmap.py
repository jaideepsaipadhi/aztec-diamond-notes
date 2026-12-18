import numpy as np, sys
import hex_lgv as H
from flint import ctx
wh,wv=np.load(sys.argv[1]); a,b,c=map(int,sys.argv[2:5]); ctx.prec=4000
def blockmean(x0,y0):
    blk=[(x0+i,y0+j) for i in range(3) for j in range(3)]
    return float(H.mean_occ(a,b,c,wh,wv,lambda X,Y: sum(1 for (p,q) in blk if X==p and Y<q)).mid())/9
out=[]
for x in range(6,b+c-8,6):
    for y in range(max(0,x-b)+3, min(x,c)+a-5,6):
        h=blockmean(x,y); hx=blockmean(x+3,y); hy=blockmean(x,y+3)
        out.append((x,y,h,hx-h,hy-h)); print(x,y,"%.5f %.5f %.5f"%(h,hx-h,hy-h),flush=True)
np.save(sys.argv[5],np.array(out))
