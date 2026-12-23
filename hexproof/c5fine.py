"""(C5) alone on a fine grid of the liquid region: min of c(x)+M+x_k X and M+|x_i|X-c(x). By symmetry x1<=x2<=x3 and its images; whole hexagon sampled at random."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from levels_liq import cval,Hx
from ineq import ser
def f(tau):
    h=Hx(tau,0.); Y,X,_=ser(tau,.5); M,X=Y,-X; rng=np.random.default_rng(0); m=[9,9]; n=0; arg=None
    for _ in range(1500):
        x=rng.uniform(-1,1,2); x=(x[0],x[1],-x.sum())
        if abs(x[2])>1: continue
        c=cval(h,x)
        if c is None: continue
        n+=1; a=(c+M+max(x)*X,M+abs(min(x))*X-c)
        if a[0]<m[0]: arg=x
        m=[min(m[0],a[0]),min(m[1],a[1])]
    return tau,n,m,arg
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for r in ex.map(f,(.6,.8,.85,.9,.95,1.0)): print("RES tau %.2f liquid points %d margins %.4f %.4f worst x %s"%(r[0],r[1],*r[2],np.round(r[3],2)),flush=True)
