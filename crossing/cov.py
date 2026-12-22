"""Independent check of Theorem C(ii): Cov(h(f1),h(f2)) for two separated faces of the gas facet, dented diamond, against Var of the discrete Gaussian at z' = z+s_w-s_b
(and Var at z for the plain diamond). Cuts: vertical, downwards from f1, f2. Prediction has no free parameter."""
import numpy as np,sys,scipy.sparse.linalg as sl
from fock import *
from aztec import rate
from coupling import cutsign
def var(z,T): k=np.arange(-30,31); w=np.exp(-np.pi*(k+z%1)**2/T); w/=w.sum(); return (w*k*k).sum()-(w*k).sum()**2
def run(par,D,ns,sep):
    f=F(*par); print("T",par[0],"angles",par[1],"t",par[2]); 
    for n in ns:
        M,W,B=K(f,n); lu=sl.splu(M); c=2*round(sep*n/2)
        S=[cutsign(W,B,(n+s,n+.5)) for s in (-c,c)]; o=[]
        ys=[sorted({y for y,x in s}) for s in S]; Y=ys[0]+[y for y in ys[1] if y not in ys[0]]; xs=sorted({x for s in S for y,x in s}); 
        E=np.zeros((len(W),len(Y))); E[Y,range(len(Y))]=1; Kx=lu.solve(E)              # K^-1(.,y)
        lt=sl.splu(M.T.tocsc()); py={y:i for i,y in enumerate(Y)}; res=[]
        def cov(G): return -sum(s1*s2*M[y1,x1]*M[y2,x2]*G(x1,y2)*G(x2,y1) for (y1,x1),s1 in S[0].items() for (y2,x2),s2 in S[1].items())
        res.append(cov(lambda x,y:Kx[x,py[y]])); z=-f.t+n*(f.g-f.b); pr=[var(z,f.T)]
        for p,r in D:
            b=B[round(2*n*p)-1,2*n+1]; w=W[0,round(2*n*(1-r))]; e=np.zeros(len(W)); e[w]=1; kw=lu.solve(e); e=np.zeros(len(B)); e[b]=1; kb=lt.solve(e)
            res.append(cov(lambda x,y:Kx[x,py[y]]-kw[x]*kb[y]/kw[b])); R=rate(f,p,r); pr.append(var(z+(0 if R['direct'] else R['sw']-R['sb']),f.T))
        print("  n",n,"measured",' '.join('%.4f'%x for x in res),"| predicted",' '.join('%.4f'%x for x in pr),flush=True)
D=[(1/8,1/8),(1/2,1/2),(3/8,5/8),(5/8,5/8),(3/4,1/2)]
print("columns: no dents,",D)
run((.5,(0.,.25,.5,.75),.1),D,(16,24,32,40),.12)
run((.5,(0.,.25,.5,.75),.3),D,(16,24,32,40),.12)
