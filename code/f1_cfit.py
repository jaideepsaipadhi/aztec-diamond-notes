import numpy as np, itertools
from bn23_fit import Q, PTS
def ptilde(e):
    d=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum(); return (w[:,None]*PTS).sum(0)-e
ns=np.arange(96,481,12); j=(ns-96)/12
R=[np.load(f'f1c_n{n}.npy',allow_pickle=True).item() for n in ns]
grid=np.linspace(0,1,41)
def lres(Y,deg):
    A=np.vander(j,deg+1); return np.concatenate([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)])
for L in (12,24,48):
    X=np.array([[r[f'f1_{L}'],r[f'f2_{L}']] for r in R])
    for deg in (1,2):
        base=np.sqrt((lres(X,deg)**2).mean())
        best=min(((np.sqrt((lres(X-np.array([ptilde(np.array(e0)+jj*np.array([0.0463,0.0461])) for jj in j]),deg)**2).mean()),e0) for e0 in itertools.product(grid,repeat=2)),key=lambda t:t[0])
        print(f"L={L} poly{deg}: smooth-only rms {base:.4f} | +ptilde(theory Δ) rms {best[0]:.4f} at e0={np.round(best[1],3)}")
from scipy.optimize import minimize
X=np.array([[r['f1_24'],r['f2_24']] for r in R])
def obj(p): e0,D=p[:2],p[2:]; return np.sqrt((lres(X-np.array([ptilde(e0+jj*D) for jj in j]),2)**2).mean())
best=min((minimize(obj,[a,b,0.0463,0.0461],method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-6,fatol=1e-8)) for a in (0.9,0.95) for b in (0.1,0.15)),key=lambda r:r.fun)
print("free Δ: rms",round(best.fun,4),"e0",best.x[:2].round(4),"Δ",best.x[2:].round(4))
res=lres(X-np.array([ptilde(best.x[:2]+jj*best.x[2:]) for jj in j]),2).reshape(2,-1).T
print(np.round(res,3).T)
def pt2(e,k):
    d=PTS-e; w=np.exp(-np.pi*k*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum(); return (w[:,None]*PTS).sum(0)-e
def obj2(p): return np.sqrt((lres(X-np.array([pt2(p[:2]+jj*p[2:4],p[4]) for jj in j]),2)**2).mean())
b2=min((minimize(obj2,list(best.x)+[k],method='Nelder-Mead',options=dict(maxiter=6000,xatol=1e-7,fatol=1e-9)) for k in (0.5,1,2)),key=lambda r:r.fun)
print("free scale: rms",round(b2.fun,4),"e0",b2.x[:2].round(3),"Δ",b2.x[2:4].round(4),"scale factor",round(b2.x[4],3))
r2=lres(X-np.array([pt2(b2.x[:2]+jj*b2.x[2:4],b2.x[4]) for jj in j]),2).reshape(2,-1).T
for a,b in ((0,11),(11,22),(22,33)): print(ns[a],ns[b-1],"rms",np.sqrt((r2[a:b]**2).mean()).round(4))
