import numpy as np
from hex_lgv import mean_occ
from flint import ctx
ctx.prec=2000
wh,wv=np.load('hexw.npy'); N=48; W=2*N
def H(x,y): return float(mean_occ(N,N,N,wh,wv,lambda X,Y,x=x,y=y: 1 if (X==x and Y<y) else 0).mid())
# hexagon in (x,y): 0<=x<=2N, max(0,x-N) <= y <= min(x,N)+N
pts=[]
for x in range(9,2*N-8,9):
    for y in range(max(0,x-N)+6, min(x,N)+N-5,9):
        h=H(x,y); hx=H(x+3,y); hy=H(x,y+3)
        pts.append((x,y,h,hx-h,hy-h))
        print(x,y,round(h,4),"dx3 %.4f dy3 %.4f"%(hx-h,hy-h),flush=True)
np.save('scanhex.npy',np.array(pts))
