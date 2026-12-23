"""Joint test of (C4),(C5) in every region: a level c with qpass_k<=c<=pass_i and L<c<U exists iff max(qpass_k,L)<=min(pass_i,U)."""
import numpy as np
from levels_liq import Grid,p_,q_
from ineq import ser
from c4proof import reach
rng=np.random.default_rng(5)
for tau in (.3,.6,.86,.9,1.):
    G=Grid(tau,nx=300,ny=40); Y,X,_=ser(tau,.5); M,X=Y,-X; g=[]
    for _ in range(70):
        x=rng.uniform(-1,1,2); x=np.array((x[0],x[1],-x.sum()))
        if abs(x[2])>1: continue
        i,j,k=np.argsort(x); F=G.F(x); pi=-reach(G,-F,p_[i]); qk=reach(G,F,q_[k])
        g.append((pi-qk, min(pi,M+abs(x[i])*X)-max(qk,-M-x[k]*X), *np.round(x,2)))
    g=np.array(g); a=g[g[:,0].argmin()]; b=g[g[:,1].argmin()]
    print("RES tau",tau,"n",len(g),"min(pass_i-qpass_k) %.4f"%a[0],"min joint gap %.4f at"%b[1],b[2:],flush=True)
