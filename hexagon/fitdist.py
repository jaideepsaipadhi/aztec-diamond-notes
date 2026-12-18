import numpy as np
from scipy.optimize import least_squares
Ns=[48,51,54,57]; K=54
P={N:np.loadtxt(f'd54_{N}.log')[:,1] for N in Ns}
nL=14; ms=np.arange(-4,5)
def model(par):
    q=par[0]; es=par[1:1+len(Ns)]; Ls=par[1+len(Ns):].reshape(len(Ns),nL)
    out={}
    for k,N in enumerate(Ns):
        D=np.exp(-np.pi*q*(ms-es[k])**2); D/=D.sum(); L=np.abs(Ls[k]); L/=L.sum()
        pr=np.zeros(K)
        for m,dm in zip(ms,D):
            for o,lo in enumerate(L): pr[(9*m+o)%K]+=dm*lo
        out[N]=pr
    return out
def res(par):
    o=model(par); return np.concatenate([np.sqrt(np.maximum(P[N],1e-12))-np.sqrt(o[N]) for N in Ns])
best=None
for e0 in (0,.25,.5,.75):
    L0=np.ones((len(Ns),nL))/nL
    par0=np.r_[2.0,[e0]*len(Ns),L0.ravel()]
    r=least_squares(res,par0)
    if best is None or r.cost<best.cost: best=r
q=best.x[0]; es=best.x[1:1+len(Ns)]%1
print("q=%.4f (scale 1/q=Im of τ^-1 analog)"%q, "e per N:",dict(zip(Ns,np.round(es,4))), "cost",best.cost)
