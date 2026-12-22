"""(B) crossed dents, two-periodic T=.5: q(f) (path goes round f, reference bottom) for f on the diagonal X=(a,a), corner side of the bubble; region of X from the zeros of dLam_X."""
import numpy as np,scipy.sparse.linalg as sl
from fock import *
from coupling import cutsign
from hx import lam
f=F(.5,(0.,.25,.5,.75),.1)
def region(X,Y):
    g=np.linspace(0,1,6001)[1:-1]; L=lam(f,(X,-Y,1-X,-(1-Y))); s=0
    for lo,hi in ((0,.25),(.25,.5),(.5,.75),(.75,1)):
        v=L(np.linspace(lo+1e-3,hi-1e-3,3000)); d=np.sign(np.diff(v)); s+=(d[1:]!=d[:-1]).sum()
    a=L(g+.25j); a=L(np.arange(4000)/4000+.5j*f.T); d=np.sign(np.diff(np.r_[a,a[0]])); m=(d!=np.roll(d,1)).sum(); return 'frozen' if s else ('gas' if m==4 else 'liquid')
A=(.14,.18,.22,.26,.32,.4,.5); print("positions",A,[region(a,a) for a in A])
for p,r in ((1/8,1/8),(1/4,1/8)):
    for n in (16,24,32,40):
        M,W,B=K(f,n); e=np.zeros(len(W)); e[W[0,round(2*n*(1-r))]]=1; kw=sl.splu(M).solve(e); e=np.zeros(len(B)); b=B[round(2*n*p)-1,2*n+1]; e[b]=1; kb=sl.splu(M.T.tocsc()).solve(e); o=[]
        for a in A:
            i0=round(2*a*n); j0=2*n*(1-a); S=cutsign(W,B,(i0,j0)); o.append(abs(sum(s*M[y,x]*kw[x]*kb[y] for (y,x),s in S.items())/kw[b]))
        print("p,r",p,r,"n",n,' '.join('%.1e'%x for x in o),flush=True)
