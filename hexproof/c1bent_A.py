"""(C1) with bent loops. Theorem H, step 3 only needs a zeta loop homotopic to V_q and an eta loop homotopic to V_p in the torus C/(2Z+i tau Z)
minus the singular points (abscissae k/6 odd, on v=0). A loop in the strip |Re u - a| < 1/3 around its own singular point a is such a loop.
Best levels: zeta*(a) = max over loops of min F, eta*(p) = min over loops of max F (bottleneck, by union-find with winding on a grid).
Gap(bent) = min(zeta* on q_i,q_j) - max(eta* on p_i,p_j), at s = 0 and s = 1/2 of the ray (-s,-s,2s) (concavity in s as in PROOF.md is NOT
claimed for bent loops: we also scan s)."""
import numpy as np,sys
from hexinv import Hx,AL,s_
A_=(1.,1.,1.)
def Fgrid(h,x,a,nx,nv):
    X=a+np.linspace(-1/3,1/3,nx+2)[1:-1]; V=np.arange(nv)*h.tau/nv; U=X[:,None]+1j*V[None,:]
    return sum(A_[k]*s_[k]*np.log(np.abs(h.Eh(AL[k],U)/h.Eh(AL[k]+1,U)))+x[k]*np.log(np.abs(h.E(AL[k],U))) for k in range(3))
def wraps(mask):
    from collections import deque
    nx,nv=mask.shape; lift=-np.ones((nx,nv),dtype=np.int64)*10**9
    for i0 in range(nx):
        for j0 in range(nv):
            if not mask[i0,j0] or lift[i0,j0]!=-10**9: continue
            lift[i0,j0]=j0; dq=deque([(i0,j0)])
            while dq:
                i,j=dq.popleft(); L=lift[i,j]
                for di,dj in ((1,0),(-1,0),(0,1),(0,-1)):
                    ii=i+di
                    if ii<0 or ii>=nx: continue
                    LL=L+dj; jj=LL%nv
                    if not mask[ii,jj]: continue
                    if lift[ii,jj]==-10**9: lift[ii,jj]=LL; dq.append((ii,jj))
                    elif lift[ii,jj]!=LL: return True
    return False
def best(G,zeta):
    lo,hi=np.percentile(G,1),np.percentile(G,99)
    for _ in range(30):
        c=(lo+hi)/2; ok=wraps(G>=c) if zeta else wraps(G<=c)
        if zeta: lo,hi=(c,hi) if ok else (lo,c)
        else: lo,hi=(lo,c) if ok else (c,hi)
    return (lo+hi)/2
nx,nv=int(sys.argv[1]),int(sys.argv[2]); A_=tuple(float(a) for a in sys.argv[3].split(','))
qq=[AL[0],AL[1]+1,AL[2]]; pp=[AL[0]+1,AL[1],AL[2]+1]
for tau in [float(a) for a in sys.argv[4:]]:
    h=Hx(tau,0.); out=[]
    for s in (0.,.125,.25,.375,.5):
        x=(-s,-s,2*s); z=min(best(Fgrid(h,x,qq[i],nx,nv),True) for i in (0,1)); e=max(best(Fgrid(h,x,pp[i],nx,nv),False) for i in (0,1))
        zs=min(Fgrid(h,x,qq[i],1,nv)[0].min() for i in (0,1)) if False else None
        out.append("s %.3f gap(bent) %+.4f"%(s,z-e))
    print("tau",tau," | ".join(out),flush=True)
