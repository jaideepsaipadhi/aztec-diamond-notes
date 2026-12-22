"""Referee test 2 (exact sampling). M in A, M' in A', independent; P = the path b->w in the superposition. Does P enter the bubble, or pass between its faces?"""
import numpy as np,ctypes,sys
from concurrent.futures import ProcessPoolExecutor
from fock import *
from coupling import cutsign
def work(a):
    n,p,r,rad,T,N,sd=a; L=ctypes.CDLL('./exact.so'); L.sample.restype=ctypes.c_double; L.seed(ctypes.c_long(sd)); P=lambda v:v.ctypes.data_as(ctypes.c_void_p)
    f=F(T,(0.,.25,.5,.75),.1); M,W,B=K(f,n); D=M.toarray(); b=(round(2*n*p)-1,2*n+1); w=(0,round(2*n*(1-r)))
    iW=list(W); iB=list(B); sets=[]
    for dent in (0,1):
        ro=[k for k in range(len(iW)) if not(dent and iW[k]==w)]; co=[k for k in range(len(iB)) if not(dent and iB[k]==b)]; G=np.ascontiguousarray(np.linalg.inv(D[np.ix_(ro,co)])); rc={c:i for i,c in enumerate(co)}
        nb=-np.ones((len(ro),4),np.int32); kv=np.zeros((len(ro),4))
        for i,y in enumerate(ro):
            m=0
            for x in np.nonzero(D[y])[0]:
                if x in rc: nb[i,m]=rc[x]; kv[i,m]=D[y,x]; m+=1
        sets.append((ro,co,G,np.empty_like(G),nb,kv,np.arange(len(ro),dtype=np.int32),np.empty(len(ro),np.int32)))
    cnt=np.zeros(4); err=0
    for _ in range(N):
        mt=[]
        for ro,co,G,H,nb,kv,od,out in sets:
            err=max(err,L.sample(len(ro),P(G),P(H),P(nb),P(kv),P(od),P(out))); mt.append({ro[i]:co[out[i]] for i in range(len(ro))})
        inv={x:y for y,x in mt[0].items()}; x=B[b]; pos=[(n-2*(rad//2),n+.5),(n,n+.5),(n+2*(rad//2),n+.5)]; net=[0,0,0]; box=0
        while 1:
            y=inv[x]; e=[(x,y,1)]; (i,j)=iW[y]; box|=abs(i-n)<=rad and abs(j-n)<=rad
            if y!=W[w]: x2=mt[1][y]; e.append((x2,y,-1))
            for xx,yy,sg in e:
                (i1,j1),(i2,j2)=iB[xx],iW[yy]
                for c,(ci,cj) in enumerate(pos):
                    if min(i1,i2)==ci and (j1+j2)/2<cj: net[c]+=sg*(1 if i1>i2 else -1)
            if y==W[w]: break
            x=x2
        cnt+=[net[1]!=0,box,net[0]!=net[1] or net[1]!=net[2],1]
    kw=np.linalg.solve(D,np.eye(len(iW))[W[w]]); kb=np.linalg.solve(D.T,np.eye(len(iB))[B[b]]); q=abs(sum(s*D[y,x]*kw[x]*kb[y] for (y,x),s in cutsign(W,B,(n,n+.5)).items())/kw[B[b]])
    return cnt,q,err
if __name__=='__main__':
    for n,rad,N in ((8,2,20000),(12,2,8000),(16,2,3000),(20,2,1500),(24,2,700)):
        with ProcessPoolExecutor(2) as ex: R=list(ex.map(work,[(n,.5,.5,rad,.4,N//2,s) for s in (1,2)]))
        c=sum(r[0] for r in R); print("n",n,"N",int(c[3]),"P(round centre) %.4f (exact %.4f)  P(enters box, radius %d) %.4f  P(passes between faces of the box) %.4f  num err %.0e"%(c[0]/c[3],R[0][1],rad,c[1]/c[3],c[2]/c[3],max(r[2] for r in R)),flush=True)
