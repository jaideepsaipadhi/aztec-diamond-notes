"""(1) rank-one diagonal rho(e)=|K(y,x)K^-1(x,w)K^-1(b,y)/K^-1(b,w)| along the vertical cut X1 ~ 0.55: predicted <= C/(n |Lam''|) in the liquid (integrable), <= C n^{-2/3} at the arctic curve,
exponentially small in facets.   (2) spread of xi = h'-h over the facet: |E xi(f)-E xi(f')| for faces f,f' inside the bubble."""
import numpy as np,scipy.sparse.linalg as sl
from fock import *
from coupling import cutsign
f=F(.4,(0.,.25,.5,.75),.1)
for p,r in ((.5,.5),(3/8,5/8)):
    for n in (16,24,32,40):
        M,W,B=K(f,n); lu=sl.splu(M); lt=sl.splu(M.T.tocsc()); b=B[round(2*n*p)-1,2*n+1]; w=W[0,round(2*n*(1-r))]
        e=np.zeros(len(W)); e[w]=1; kw=lu.solve(e); e=np.zeros(len(B)); e[b]=1; kb=lt.solve(e); iw={v:k for k,v in W.items()}
        i0=2*round(.55*n); rho={}; sg={}
        for (y,x),s in cutsign(W,B,(i0,3*n)).items():
            t=M[y,x]*kw[x]*kb[y]/kw[b]; j=iw[y][1]; rho[j]=rho.get(j,0)+abs(t); sg[j]=sg.get(j,0)+s*t
        J=np.array(sorted(rho)); v=np.array([rho[j] for j in J]); g=np.cumsum([sg[j] for j in J]); Yd=1-J/(2*n)
        prof=' '.join('%.1e'%v[np.argmin(abs(Yd-q))] for q in (.98,.92,.85,.8,.75,.7,.65,.6,.55,.5)); mid=[g[np.argmin(abs(Yd-q))] for q in (.56,.53,.5,.47,.44)]
        print("p,r",p,r,"n",n,"rho at Y=.98,.92,.85,.8,.75,.7,.65,.6,.55,.5:",prof,"| sum rho(lower half) %.3f max*n^(2/3) %.3f"%(v[Yd>.5].sum(),v[Yd>.5].max()*n**(2/3)),"| E xi near centre",' '.join('%.4f'%abs(q) for q in mid),flush=True)
