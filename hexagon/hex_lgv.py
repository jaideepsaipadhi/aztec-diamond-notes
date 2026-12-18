"""Exact mean heights for lozenge tilings of the hexagon (a,b,c) with 3-periodic weights, via Lindstrom-Gessel-Viennot
in ball arithmetic (python-flint arb): a non-intersecting paths A_i=(0,i) -> B_i=(b+c, c+i), steps H=(1,0), D=(1,1),
step weights wh[x%3][y%3], wd[x%3][y%3] (third lozenge type weight 1).
E[sum_v c(v) n(v)] = d/dlam log det M(lam), tilt e^{lam c(v)} on every step entering v; computed as tr(M^{-1} M')."""
import numpy as np, sys
from flint import arb, arb_mat, ctx
ctx.prec=400
def mean_occ(a,b,c,wh,wv,cfun):
    W=b+c; WH=[[arb(wh[i][j]) for j in range(3)] for i in range(3)]; WD=[[arb(wv[i][j]) for j in range(3)] for i in range(3)]
    M=arb_mat(a,a); Md=arb_mat(a,a)
    for i in range(a):
        ylo,yhi=0,c+a-1
        val={ (0,i):arb(1)}; der={(0,i):arb(0)}
        for x in range(1,W+1):
            for y in range(i, min(yhi,i+x)+1):
                v=arb(0); dv=arb(0)
                if (x-1,y) in val:
                    w=WH[(x-1)%3][y%3]; v+=val[(x-1,y)]*w; dv+=der[(x-1,y)]*w
                if (x-1,y-1) in val:
                    w=WD[(x-1)%3][(y-1)%3]; v+=val[(x-1,y-1)]*w; dv+=der[(x-1,y-1)]*w
                cv=cfun(x,y)
                if cv: dv+=v*cv
                val[(x,y)]=v; der[(x,y)]=dv
        for j in range(a):
            key=(W,c+j)
            M[i,j]=val.get(key,arb(0)); Md[i,j]=der.get(key,arb(0))
    X=M.solve(Md)
    return sum((X[j,j] for j in range(a)),arb(0))
if __name__=="__main__":
    rng=np.random.default_rng(1); wh=np.exp(rng.normal(0,.5,(3,3))); wv=np.exp(rng.normal(0,.5,(3,3)))
    a=b=c=6
    # check: occupancy summed over a column x (0<x<b+c) equals a
    for x in (3,7):
        s=mean_occ(a,b,c,wh,wv,lambda X,Y,x=x: 1 if X==x else 0); print("column",x,"sum occ",s)
    # finite-difference check of one vertex probability
    import itertools
