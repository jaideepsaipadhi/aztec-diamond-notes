"""Lemma 4(b) test: exact K^-1(x1,y2) (high precision) for gas pairs; rate (1/n)log|K| against m(X2)-M(X1) (arcs) and min_A1(Lam2-Lam1) (loop). Claim: rate = loop value if interlaced (a), = arc value if not (b)."""
import numpy as np,sys
from concurrent.futures import ProcessPoolExecutor
from flint import arb,arb_mat,ctx
from fock import *
from ref1 import facet
from ref3pos import pos
def solve(par,n,y,xs):          # column K^-1(.,y), y=(i,j) white; shooting
    f=F(*par); ctx.prec=30*n+400; M,W,B=K(f,n); M=M.tocsr(); nc=n+1; Z=arb(0); kk=lambda i,j,a,b: arb(float(M[W[i,j],B[i+a,j+b]])); prev=None; keep={}
    for i in range(0,2*n+1,2):
        cur=[]
        if i<2*n: r=np.array([Z]*nc,dtype=object); r[i//2]=arb(1); cur.append(r)
        else: rows=[]
        for l,j in enumerate(range(2,2*n+1,2)):
            v=np.array([Z]*nc,dtype=object)
            if (i,j)==y: v[n]=arb(1)
            if prev is not None: v=v-prev[l]*kk(i,j,-1,-1)-prev[l+1]*kk(i,j,-1,1)
            if i<2*n: cur.append((v-cur[l]*kk(i,j,1,-1))*(1/kk(i,j,1,1)))
            else: rows.append(v)
        if i<2*n:
            for x in xs:
                if x[0]==i+1: keep[x]=cur[(x[1]-1)//2]
            prev=cur
    X=arb_mat([list(r[:n]) for r in rows]).solve(arb_mat([[-r[n]] for r in rows])); o={}
    for x in xs:
        s=keep[x][n]
        for a in range(n): s=s+keep[x][a]*X[a,0]
        assert s.rel_accuracy_bits()>40; o[x]=float(abs(s).log())
    return o
def job(a):
    par,n,X1,X2=a; x=(2*round(X1[0]*n)+1,2*round((1-X1[1])*n)+1); y=(2*round(X2[0]*n),2*round((1-X2[1])*n)); return solve(par,n,y,[x])[x]
if __name__=='__main__':
    rng=np.random.default_rng(3); L=[]
    while len(L)<4:
        a=np.sort(rng.random(4)); a-=a[0]
        if min(np.diff(np.r_[a,1]))>.08: L.append((rng.uniform(.25,.8),tuple(a),.1))
    J=[]
    for par in (L[3],(.5,(0.,.25,.5,.75),.1)):
        O=facet(F(*par),25); A=np.array([o[2] for o in O]); pp=[pos(o[2]) for o in O]; c=[]
        for i,o in enumerate(O):
            lo,hi=sorted(pp[i][0]); mh=(A-A[i]).min(1)
            for j,q in enumerate(O): il=sum(lo<v<hi for v in pp[j][1])==1; arc=q[3]-o[4]; c.append((il,mh[j]-arc,o[:2],q[:2],arc,mh[j]))
        non=sorted([t for t in c if not t[0]],key=lambda t:-t[1])[:2]; inn=[t for t in c if t[0] and t[1]>.05]; inn=[inn[k] for k in rng.integers(0,len(inn),2)]
        J+=[(par,)+t for t in non+inn]
    ns=(24,48,96); T=[(j[0],n,j[3],j[4]) for j in J for n in ns]
    with ProcessPoolExecutor(2) as ex: R=list(ex.map(job,T))
    for k,j in enumerate(J):
        v=R[3*k:3*k+3]; print("interlaced (a)" if j[1] else "NOT interlaced (b)","X1 (%.2f,%.2f) X2 (%.2f,%.2f)"%(*j[3],*j[4]),"arc value %.4f loop value %.4f | measured slopes %.4f %.4f"%(j[5],j[6],(v[1]-v[0])/24,(v[2]-v[1])/48),flush=True)
