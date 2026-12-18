import numpy as np, itertools, sys
from scipy.optimize import minimize
from bn23_fit import Q
PTS=np.array(list(itertools.product(range(-6,7),repeat=2)))
def pt(e,k=1):
    d=PTS-e; w=np.exp(-np.pi*k*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum(); return (w[:,None]*PTS).sum(0)-e
def fitclass(ns,deg=2,lock=None):
    j=(ns-ns[0])/12
    X=np.array([[np.load(f'f1d_n{n}.npy',allow_pickle=True).item()[f'{k}_24'] for k in ('f1','f2')] for n in ns])
    A=np.vander(j,deg+1)
    lres=lambda Y: np.concatenate([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)])
    def f(p):
        D=lock if lock is not None else p[2:4]; k=p[-1]
        return np.sqrt((lres(X-np.array([pt(p[:2]+jj*D,k) for jj in j]))**2).mean())
    starts=[[a,b]+([] if lock is not None else [0.046,0.046])+[1.0] for a in np.arange(0,1,.2) for b in np.arange(0,1,.2)]
    return min((minimize(f,s,method='Nelder-Mead',options=dict(maxiter=8000,xatol=1e-7,fatol=1e-10)) for s in starts),key=lambda r:r.fun)
for lab,ns in (("class0 96..552",np.arange(96,553,12)),("class6 102..474",np.arange(102,475,12)),("class0 96..300",np.arange(96,301,12)),("class0 312..552",np.arange(312,553,12))):
    r=fitclass(ns); print(lab,"rms %.4f"%r.fun,"e0",(r.x[:2]%1).round(3),"Δ",r.x[2:4].round(4),"scale",round(r.x[4],3))
print("--- theory Δ locked, scale free ---")
for lab,ns in (("class0",np.arange(96,553,12)),("class6",np.arange(102,475,12))):
    r=fitclass(ns,lock=np.array([0.0463,0.0461])); print(lab,"rms %.4f"%r.fun,"e0",(r.x[:2]%1).round(3),"scale",round(r.x[-1],3))
    for k in (1.0,):
        pass
