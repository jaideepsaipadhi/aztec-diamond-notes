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
import sys
# exact macroscopic points x=k/12 (sum zero), exponents from x itself; fit err ~ N^-p e^{rate N}
PT=[(-5,-5,10),(-4,-4,8),(-7,-3,10)]
from hexinv import s_
tau=float(sys.argv[1]); h=Hx(tau,.1); H=HP(tau,.1); Y,X,_=ser(tau,.5); M,X=Y,-X; E={p:[] for p in PT}; NN=(24,36,48)
for N in NN:
    W,B,I,r,q,v=setup(h,N); lu=sl.splu(sp.csc_matrix((v,(r,q)),shape=(len(W),len(B))))
    for p in PT:
        w=tuple(int(t*N//12)-(m==2) for m,t in enumerate(p)); iw=int(np.where((W==w).all(1))[0][0]); rhs=np.zeros(len(W),np.longdouble); rhs[iw]=1; g=np.zeros(len(B),np.longdouble)
        for _ in range(4):
            z=rhs.copy(); np.subtract.at(z,r,v.astype(np.longdouble)*g[q]); g=g+lu.solve(z.astype(float))
        bs=[tuple(int(t) for t in np.array(w)+np.eye(3,dtype=int)[i]+np.eye(3,dtype=int)[j]) for i,j in ((0,1),(1,2),(2,0))]; P=approx(H,N,bs,[w],[(0,0,0)],M=128,rad=.12)
        E[p].append(max(abs(complex(P[k,0])-float(g[I[b[0]+N,b[1]+N]]))*v[(r==iw)&(q==I[b[0]+N,b[1]+N])][0] for k,b in enumerate(bs)))
for p in PT:
    x=np.array(p)/12; c=cval(h,x); u=np.linspace(0,2,4001)[:-1]+1j*tau/2; F=sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u)))+x[k]*np.log(abs(h.E(AL[k],u))) for k in range(3)); ex=[(round(float(u[i].real),2),round(float(F[i]),4)) for i in range(4000) if (F[i]-F[i-1])*(F[(i+1)%4000]-F[i])<0]
    L=-M-x[2]*X; U=M+abs(x[0])*X; e=E[p]; ra=[np.log(b/a)/12 for a,b in zip(e,e[1:])]; r32=[y+1.5*np.log(b/a)/12 for y,a,b in zip(ra,NN,NN[1:])]
    print("RES tau",tau,"x*12",p,"err"," ".join("%.1e"%t for t in e),"| rate after N^-3/2:"," ".join("%+.4f"%t for t in r32),"| after N^-1:"," ".join("%+.4f"%(y+np.log(b/a)/12) for y,a,b in zip(ra,NN,NN[1:])),"| -2M %.4f"%(-2*M),"scaled"," ".join("%.2e"%(t*n**1.5*np.exp(2*M*n)) for t,n in zip(e,NN)),"| L-c",None if c is None else round(L-c,4),"c-U",None if c is None else round(c-U,4),"L %.4f U %.4f c %s"%(L,U,c),"oval crit (Re u,level)",ex,flush=True)
