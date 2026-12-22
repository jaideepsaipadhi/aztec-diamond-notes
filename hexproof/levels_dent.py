"""Levels needed for one black dent b on the side n_1=N, x_b=(1,x,-1-x), -1<x<0 (white dents follow by u->-u symmetries).
A = F_b at the outer-oval saddle s_b (between p3 and p2, near q1). Loops from the outer to the inner oval, mountain pass on a grid.
 D1: best loop through the q3 (or q2) side: level - A must be >0 (other zeta loop is negligible)
 D0: best loop leaving from s_b: level - A must be >=0 (=0: the saddle itself is the minimum)
 S(cell): single integrals to a white w' on the three rays: min over s' of  phi(s')-A-rate, rate = mountain pass of F_{w'}-F_b in the cell; must be >0"""
import numpy as np,heapq,sys
from hexinv import Hx,AL,s_
def setup(tau,nx=240,ny=40):
    h=Hx(tau,0.); re=np.arange(nx)*2/nx+1/nx*.37; im=np.linspace(0,tau/2,ny+1); im[0]=1e-6; U=re[None,:]+1j*im[:,None]
    LR=sum(s_[k]*(np.log(abs(h.Eh(AL[k],U)))-np.log(abs(h.Eh(AL[k]+1,U)))) for k in range(3)); LE=np.array([np.log(abs(h.E(AL[k],U))) for k in range(3)]); return h,re,U,LR,LE
def pas(Z,starts):   # largest L with a path from a start column (row 0) to the last row with Z>=L
    ny,nx=Z.shape; best=np.full(Z.shape,-np.inf); H=[]
    for c in starts: best[0,c]=Z[0,c]; H.append((-Z[0,c],0,c))
    heapq.heapify(H)
    while H:
        v,r,c=heapq.heappop(H); v=-v
        if r==ny-1: return v
        if v<best[r,c]: continue
        for dr in (-1,0,1):
            for dc in (-1,0,1):
                a,b=r+dr,(c+dc)%nx
                if 0<=a<ny:
                    w=min(v,Z[a,b])
                    if w>best[a,b]: best[a,b]=w; heapq.heappush(H,(-w,a,b))
    return -np.inf
if __name__=='__main__':
    for tau in (.2,.3,.45,.6,1.):
        h,re,U,LR,LE=setup(tau); v=1j*tau/2; X=np.log(abs(h.E(0.,1/3+v)))-np.log(abs(h.E(0.,v)))
        ini=lambda lo,hi:[k for k,r in enumerate(re) if lo<(r-lo)%2+lo<hi]
        for x in (-.95,-.8,-.65,-.5):
            xb=(1.,x,-1-x); Fb=LR+sum(xb[k]*LE[k] for k in range(3)); I=ini(-1/6+.005,.5-.005); k0=max(I,key=lambda k:Fb[0,k]); A=Fb[0,k0]
            D0=pas(Fb,[k0])-A; D1=pas(Fb,ini(5/6-.02,5/6+.02))-A; D2=pas(Fb,ini(1.5-.02,1.5+.02))-A; out=[]
            for lo in (1/6,1/2,5/6):
                w=9
                for s in np.linspace(0,.5,6):
                    for ax in range(3):
                        c=np.full(3,-s); c[ax]=2*s; Fw=LR+sum(c[k]*LE[k] for k in range(3)); w=min(w,s*X-A+pas(Fb-Fw,ini(lo+.005,lo+1/3-.005)))
                out.append(w)
            print("tau",tau,"x %.2f"%x,"s_b %.3f"%re[k0],"A %.3f | D0 %.3f D1(q3) %.3f (q2) %.3f | singles by cell (1/6,1/2),(1/2,5/6),(5/6,7/6): %.3f %.3f %.3f"%(A,D0,D1,D2,*out),flush=True)
