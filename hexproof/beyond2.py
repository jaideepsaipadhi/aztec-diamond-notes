"""As beyond.py, large N by sparse LU + refinement with extended-precision residuals, at x_3 close to 1 where the bound exponent N(L-c) is POSITIVE. If the bound were attained the error would grow with N."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from flint import ctx
from hexinv import Hx,AL
from hp_hex import HP,approx
from levels_liq import cval
from ineq import ser
ctx.prec=500
def setup(h,N):
    n=np.arange(-N,N+1); a,b=np.meshgrid(n,n,indexing='ij'); c=-1-a-b; ok=(a<N)&(b<N)&(c>=-N)&(c<N); W=np.stack([a[ok],b[ok],c[ok]],1); c=1-a-b; ok=(a>-N)&(b>-N)&(c>-N)&(c<=N); B=np.stack([a[ok],b[ok],c[ok]],1)
    I=-np.ones((2*N+3,2*N+3),int); I[B[:,0]+N,B[:,1]+N]=np.arange(len(B)); r=[];q=[];v=[]; e=np.eye(3,dtype=int)
    for i,j in ((0,1),(1,2),(2,0)):
        b_=W+e[i]+e[j]; good=((b_<=N)&(b_>-N)).all(1); r.append(np.where(good)[0]); q.append(I[b_[good,0]+N,b_[good,1]+N]); v.append(h.E(AL[i],AL[j])/(h.th(h.t+(W[good]+e[i])@AL)*h.th(h.t+(W[good]+e[j])@AL)))
    return W,B,I,np.concatenate(r),np.concatenate(q),np.concatenate(v)
for tau in (1.25,1.5):
    h=Hx(tau,.1); H=HP(tau,.1); Y,X,_=ser(tau,.5); M,X=Y,-X
    for x3 in (.85,.95):
        T=[]
        for N in (20,30,40,56,72):
            w3=int(round(x3*N)); w3-=(w3+1)%2; a=(-1-w3)//2; w=(a,-1-w3-a,w3); W,B,I,r,q,v=setup(h,N); A=sp.csc_matrix((v,(r,q)),shape=(len(W),len(B))); lu=sl.splu(A); iw=int(np.where((W==w).all(1))[0][0]); rhs=np.zeros(len(W),np.longdouble); rhs[iw]=1; g=np.zeros(len(B),np.longdouble)
            for _ in range(4):
                z=rhs.copy(); np.subtract.at(z,r,v.astype(np.longdouble)*g[q]); d=lu.solve(z.astype(float)); g=g+d
            bs=[tuple(int(t) for t in np.array(w)+np.eye(3,dtype=int)[i]+np.eye(3,dtype=int)[j]) for i,j in ((0,1),(1,2),(2,0))]; bs=[b for b in bs if max(b)<=N and min(b)>-N]; P=approx(H,N,bs,[w],[(0,0,0)],M=256,rad=.12); x=np.array(w)/N; c=cval(h,x)
            err=0
            for k,b in enumerate(bs): jb=I[b[0]+N,b[1]+N]; kk=v[(r==iw)&(q==jb)][0]; err=max(err,abs(complex(P[k,0])*kk-float(g[jb])*kk))
            T.append("N=%d: %.1e (%s, solver %.0e)"%(N,err,'-' if c is None else "%+.2f"%(N*(-M-x[2]*X-c)),abs(d).max()/float(abs(g).max())))
        print("RES tau",tau,"x3",x3,"; ".join(T),flush=True)
