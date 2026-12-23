"""Checks for the proof of (C4),(C5). pass_l(x) = lowest level at which the sublevel component of p_l reaches the inner oval; qpass_l = highest level at which the superlevel component of q_l does.
(T) threshold D(tau)=M+X+min(Y+X_)>0. (V) pass_k<=-M-x_k X, qpass_i>=M+|x_i|X. (P1) pass_i>=pass_j; (Q1) qpass_k<=qpass_j, for x_i<x_j<x_k. Grid errors ~ 1e-3."""
import heapq,numpy as np
from flint import arb,ctx
from levels_liq import Grid,p_,q_
from ineq import ser,prove,ck
def D(r):
    L=-r.log(); s=L/4-arb(2).log()-2*sum((-1)**k*(1+r**k).log() for k in range(1,10)); X=L/3-arb(2).log()-sum(ck(k)*(1+r**k).log() for k in range(1,10)); A=-L/12+sum((ck(k)-2*(-1)**k)*(1-r**k).log() for k in range(1,10)); return s+X+A
def reach(G,Z,center):       # max level of path from pole `center` (Z=+inf there) to the inner boundary
    ny,m=Z.shape; c0=int(np.argmin(abs(G.re-center))); best=np.full(Z.shape,-np.inf); best[0,c0]=np.inf; H=[(-1e9,0,c0)]
    while H:
        v,r,c=heapq.heappop(H); v=-v
        if r==ny-1: return v
        if v<best[r,c] and best[r,c]!=np.inf: continue
        for dr in (-1,0,1):
            for dc in (-1,0,1):
                a,b=r+dr,c+dc
                if 0<=a<ny and 0<=b<m:
                    w=min(v,Z[a,b])
                    if w>best[a,b]: best[a,b]=w; heapq.heappush(H,(-w,a,b))
if __name__=='__main__':
    ctx.prec=80; f=lambda tau:D((-2*arb.pi()/(3*arb(tau))).exp()); lo,hi=.7,1.
    for _ in range(50): m=(lo+hi)/2; lo,hi=(m,hi) if f(m)>0 else (lo,m)
    print("RES threshold tau_0 = %.6f"%lo, "D>0 for all r in [1e-6,r(.868)]:",prove(D,[(1e-6,float(np.exp(-2*np.pi/3/.868)))]))
    rng=np.random.default_rng(0)
    for tau in (.3,.6,.85):
        G=Grid(tau,nx=300,ny=40); Y,X,_=ser(tau,.5); M,X=Y,-X; w=np.zeros(4)-9
        for _ in range(60):
            x=rng.uniform(-1,1,2); x=np.array((x[0],x[1],-x.sum())); 
            if abs(x[2])>1: continue
            i,j,k=np.argsort(x); F=G.F(x); P=[-reach(G,-F,p_[l]) for l in range(3)]; Q=[reach(G,F,q_[l]) for l in range(3)]
            w=np.maximum(w,[P[k]-(-M-x[k]*X),(M+abs(x[i])*X)-Q[i],P[j]-P[i],Q[k]-Q[j]])
        print("RES tau",tau,"max violation (should be <= grid error): V %.4f %.4f P1 %.4f Q1 %.4f"%tuple(w),flush=True)
