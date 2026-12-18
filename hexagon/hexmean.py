import numpy as np, sys
import hex_lgv as H
from flint import ctx
wh,wv=np.load('hexw.npy')
for N in range(int(sys.argv[1]),int(sys.argv[2])+1,3):
    ctx.prec=max(1000,50*N)
    blk=[(N+i,N+j) for i in range(3) for j in range(3)]
    def c(X,Y):
        return sum(1 for (x0,y0) in blk if X==x0 and Y<y0)
    s=H.mean_occ(N,N,N,wh,wv,c)
    print(N, float(s.mid())/9, float(s.rad()), flush=True)
