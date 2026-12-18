import numpy as np
from scipy.optimize import least_squares
Ns=[48,51,54,57]; K=54
P={N:np.loadtxt(f'd54_{N}.log')[:,1] for N in Ns}
oN={N:(3*N-(9*N//2-9)) for N in Ns}
nL=16; ms=np.arange(-4,5)
def model(par):
    q=par[0]; es=par[1:1+len(Ns)]; L=np.abs(par[1+len(Ns):]); L/=L.sum(); out={}
    for k,N in enumerate(Ns):
        D=np.exp(-np.pi*q*(ms-es[k])**2); D/=D.sum(); pr=np.zeros(K)
        for m,dm in zip(ms,D):
            for o,lo in enumerate(L): pr[(9*m+o-8+oN[N])%K]+=dm*lo
        out[N]=pr
    return out
def res(par):
    o=model(par); return np.concatenate([np.sqrt(np.maximum(P[N],1e-14))-np.sqrt(o[N]) for N in Ns])
best=None
rng=np.random.default_rng(0)
for t in range(12):
    par0=np.r_[rng.uniform(1,4),rng.uniform(-1,1,len(Ns)),np.ones(nL)/nL]
    r=least_squares(res,par0)
    if best is None or r.cost<best.cost: best=r
q=best.x[0]; es=best.x[1:1+len(Ns)]
print("q=%.4f"%q,"e per N:",dict(zip(Ns,np.round(es,4))),"cost %.2e"%best.cost)
print("e differences N->N+3:",np.round(np.diff(es),4))
