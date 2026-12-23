"""Sparse version (splu + refinement in long double) of twogas.py/cutdata."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from blind import Hx,AL
class Hex:
    def __init__(s,h,A):
        s.h,s.A=h,A; R=max(A)+2; n=np.arange(-R,R+1); a,b=np.meshgrid(n,n,indexing='ij'); a=a.ravel();b=b.ravel()
        def pts(t,lo,hi): v=np.stack([a,b,t-a-b],1); return v[np.all([(v[:,k]>=-A[k]+lo)&(v[:,k]<=A[k]+hi) for k in range(3)],0)]
        s.W=pts(-1,0,-1); s.B=pts(1,1,0); s.S=S=2*R+3; s.o=R+1; s.ib=-np.ones((S,S),int); s.ib[s.B[:,0]+s.o,s.B[:,1]+s.o]=range(len(s.B)); s.iw=-np.ones((S,S),int); s.iw[s.W[:,0]+s.o,s.W[:,1]+s.o]=range(len(s.W)); I=np.eye(3,dtype=int); s.r=[];s.c=[];s.v=[]; s.edge=[]
        for i,j in ((0,1),(1,2),(2,0)):
            b_=s.W+I[i]+I[j]; ok=np.all([(b_[:,k]>-A[k])&(b_[:,k]<=A[k]) for k in range(3)],0); w=np.where(ok)[0]; s.r.append(w); s.c.append(s.ib[b_[w,0]+s.o,b_[w,1]+s.o]); s.v.append(h.E(AL[i],AL[j])/(h.th(h.t+(s.W[w]+I[i])@AL)*h.th(h.t+(s.W[w]+I[j])@AL)))
        s.rr,s.cc,s.vv=map(np.concatenate,(s.r,s.c,s.v)); s.lu=sl.splu(sp.csc_matrix((s.vv,(s.rr,s.cc)),shape=(len(s.W),len(s.B))))
    def col(s,w):   # K^{-1}(.,w)
        k=s.iw[w[0]+s.o,w[1]+s.o]; f=np.zeros(len(s.W),np.longdouble); f[k]=1; g=np.zeros(len(s.B),np.longdouble)
        for _ in range(3): z=f.copy(); np.subtract.at(z,s.rr,s.vv.astype(np.longdouble)*g[s.cc]); g=g+s.lu.solve(z.astype(float))
        return g.astype(float)
    def K(s,w,b):
        for (i,j) in ((0,1),(1,2),(2,0)):
            e=np.zeros(3,int); e[i]=e[j]=1
            if tuple(np.array(w)+e)==tuple(b): f=np.array(w); g=f.copy(); f[i]+=1; g[j]+=1; return s.h.E(AL[i],AL[j])/(s.h.th(s.h.t+f@AL)*s.h.th(s.h.t+g@AL))
        return 0.
    def prob(s,w): g=s.col(w); return np.array([s.K(w,tuple(np.array(w)+np.eye(3,dtype=int)[i]+np.eye(3,dtype=int)[j]))*(g[s.ib[w[0]+s.o+(i==0)+(j==0),w[1]+s.o+(i==1)+(j==1)]]) for i,j in ((0,1),(1,2),(2,0))])
if __name__=='__main__':
    import sys,time
    tau=float(sys.argv[1]); h=Hx(tau,.1); G=Hex(h,(40,)*3); gas={(w[1]+2*w[2])%3:G.prob(w) for w in ((0,-1,0),(1,-2,0),(2,-3,0))}
    for N in map(int,sys.argv[3:]):
        r=float(sys.argv[2]); L3=int(round(r*N/2))*2; t0=time.time(); X=Hex(h,(((N+L3)//2,)*2+(N,))); o=[]
        for m in range(0,(N+L3)//2,max(1,N//12)): w=(m,-m-1,0); o.append("%.2f:%.0e"%(m/N,abs(X.prob(w)-gas[(w[1])%3]).max()))
        print("RES tau",tau,"sides",(N,N,L3),"dev at m/N:"," ".join(o),"time %.0f"%(time.time()-t0),flush=True)
