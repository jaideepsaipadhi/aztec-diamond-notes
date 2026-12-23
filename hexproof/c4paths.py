"""Correct joint test (circles may be pairs of loops ending on the inner oval) along the summation paths x+m(e_k-e_i) that start in the liquid region."""
import numpy as np
from levels_liq import Grid,around,cval,p_,q_
from ineq import ser
rng=np.random.default_rng(7); PP=sorted(v+2*z for v in p_ for z in (-1,0,1)); QQ=sorted(v+2*z for v in q_ for z in (-1,0,1))
for tau in (.45,.7,.86):
    G=Grid(tau,nx=240,ny=30); Y,X,_=ser(tau,.5); M,X=Y,-X; ms=9; n=0; ent=0; cnt=dict(L=0,G=0,F=0)
    for _ in range(12):
        while 1:
            x=np.sort(rng.uniform(-.9,.9,3)); x[1]=-x[0]-x[2]
            if x[0]<x[1]<x[2] and cval(G.h,x) is not None: break
        for s in np.linspace(0,min(1+x[0],1-x[2])*.98,6):
            y=x+s*np.array((-1,0,1)); F=G.F(y); Z=around(G,F,p_[0],PP); H=-around(G,-F,q_[2],QQ); c=cval(G.h,y); Lo,U=-M-y[2]*X,M+abs(y[0])*X
            pas=max(y)<.45 and c is None; cnt['L' if c is not None else 'G' if pas else 'F']+=1; ms=min(ms,min(Z,U)-max(H,Lo)); n+=1
    print("RES tau",tau,"points",n,cnt,"min joint gap %.4f (>= -grid error)"%ms,flush=True)
