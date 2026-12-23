"""Level conditions for the liquid region of the hexagon, on a grid of points x in one sixth of the hexagon (x1<=x2<=x3 up to symmetry: all orders tested on a coarser grid).
F=F_x on the double cover. (C4): zeta level Z(x) = best level of a circle round p_i (i=argmin x), F>=Z; eta level H(x) = best level of a circle round q_k (k=argmax x), F<=H. Circles may be split into two vertical loops ending on the inner oval.
 Need Z>=c>=H in the liquid region (c=critical value; Z=H=c), Z>H in gas and frozen. (C5): -M-x_k X < H and Z < ... precisely  c > -M-x_k X and c < M+|x_i| X (gas/frozen: some level between H and Z satisfies both).
Search on the horizontally unwrapped strip (4 units), inner boundary = one node."""
import sys,heapq,numpy as np
from hexinv import Hx,AL,s_
from ineq import ser
p_=(7/6,1/2,11/6); q_=(1/6,3/2,5/6)
class Grid:
    def __init__(g,tau,nx=360,ny=36):
        g.h=h=Hx(tau,0.); g.nx=nx; g.re=(np.arange(2*nx)+.5)*2/nx-1.; y=np.linspace(0,1,ny+1); g.im=tau/2*y; g.im=g.im+0; U=g.re[None,:]+1j*np.maximum(g.im,1e-7)[:,None]
        g.LR=sum(s_[k]*(np.log(abs(h.Eh(AL[k],U)))-np.log(abs(h.Eh(AL[k]+1,U)))) for k in range(3)); g.LE=[np.log(abs(h.E(AL[k],U))) for k in range(3)]
    def F(g,x): return g.LR+sum(x[k]*g.LE[k] for k in range(3))
def around(G,Z,center,others):  # max level of a curve over `center` joining the real arcs on its two sides (arcs end at the nearest `others`), maximise min Z
    lo=max(o for o in others if o<center-1e-9); hi=min(o for o in others if o>center+1e-9); ny,m=Z.shape; L=[c for c in range(m) if lo<G.re[c]<center]; R=set(c for c in range(m) if center<G.re[c]<hi)
    best=np.full(Z.shape,-np.inf); inner=-np.inf; H=[]
    for c in L: best[0,c]=Z[0,c]; H.append((-Z[0,c],0,c))
    heapq.heapify(H)
    while H:
        v,r,c=heapq.heappop(H); v=-v
        if r==-1:
            for c2 in range(m):
                w=min(v,Z[ny-1,c2])
                if w>best[ny-1,c2]: best[ny-1,c2]=w; heapq.heappush(H,(-w,ny-1,c2))
            continue
        if v<best[r,c]: continue
        if r==0 and c in R: return v
        if r==ny-1 and v>inner: inner=v; heapq.heappush(H,(-v,-1,0))
        for dr in (-1,0,1):
            for dc in (-1,0,1):
                a,b=r+dr,c+dc
                if 0<=a<ny and 0<=b<m:
                    if a==0 and not(lo<G.re[b]<hi): continue
                    w=min(v,Z[a,b])
                    if w>best[a,b]: best[a,b]=w; heapq.heappush(H,(-w,a,b))
    return -np.inf
def lift(v): return v if -.2<v<2.2 else v
def cval(h,x):
    e=[(AL[k],x[k]+s_[k]) for k in range(3)]+[(AL[k]+1,x[k]-s_[k]) for k in range(3)]; hh=1e-5; T=h.tau; g=lambda u:sum(c*(np.log(h.Eh(a,u+hh)/h.Eh(a,u))-np.log(h.Eh(a,u-hh)/h.Eh(a,u))) for a,c in e)/(2*hh)
    rng=np.random.default_rng(1)
    for _ in range(25):
        u=2*rng.random()+1j*rng.random()*T/2
        for _ in range(40):
            s=g(u)*2e-4/(g(u+1e-4)-g(u-1e-4)); u-=s*min(1,.1/abs(s))
            if abs(s)<1e-10: break
        if abs(g(u))<1e-5 and .005*T<u.imag<.495*T: return sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u)))+x[k]*np.log(abs(h.E(AL[k],u))) for k in range(3))
    return None
if __name__=='__main__':
    for tau in map(float,sys.argv[1:]):
        G=Grid(tau); Y,X,_=ser(tau,.5); M,X=Y,-X; liq=[];oth=[]
        for a in np.linspace(-.97,.97,25):
            for b in np.linspace(-.97,.97,25):
                x=(a+.003,b-.001,-a-b-.002)
                if max(map(abs,x))>.985: continue
                i,k=int(np.argmin(x)),int(np.argmax(x)); Fx=G.F(x); P=sorted(v+2*z for v in p_ for z in (-1,0,1)); Q=sorted(v+2*z for v in q_ for z in (-1,0,1)); pc=p_[i] if p_[i]<1.9 else p_[i]; qc=q_[k]
                Z=around(G,Fx,pc,P); H=-around(G,-Fx,qc,Q); c=cval(G.h,x)
                if c is not None: liq.append((Z-c,c-H,c+M+x[k]*X,M+abs(x[i])*X-c,x))
                else: lo,hi=max(H,-M-x[k]*X),min(Z,M+abs(x[i])*X); oth.append((Z-H,hi-lo,x))
        A=np.array([l[:4] for l in liq]); B=np.array([o[:2] for o in oth]) if oth else np.zeros((1,2)); print("tau",tau,"M %.3f X %.3f"%(M,X),"| liquid pts",len(liq),"min Z-c %.4f, min c-H %.4f (grid error expected), C5 margins %.4f %.4f"%tuple(A.min(0)) if len(liq) else '',"| gas/frozen pts",len(oth),"min Z-H %.4f, min window %.4f"%tuple(B.min(0)),flush=True)
