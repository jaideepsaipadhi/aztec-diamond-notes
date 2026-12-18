import numpy as np, itertools
from scipy.optimize import minimize
from bn23_fit import Q
PTS=np.array(list(itertools.product(range(-6,7),repeat=2)))
def pt(e,k):
    e=np.asarray(e)%1; d=PTS-e; w=np.exp(-np.pi*k*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum(); return (w[:,None]*PTS).sum(0)-e
Dth=np.array([0.0463,0.0461])
def fit(D, lock=True):
    ns=D[:,0]; X=D[:,1:]; j=(ns-ns[0])/12
    A=np.c_[ns,np.ones_like(ns),1/ns]
    lres=lambda Y: np.concatenate([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)])
    def f(p):
        Dv=Dth if lock else p[2:4]; return np.sqrt((lres(X-np.array([pt(p[:2]+jj*Dv,p[-1]) for jj in j]))**2).mean())
    st=[[a,b]+([] if lock else list(Dth))+[0.85] for a in np.arange(0,1,.2) for b in np.arange(0,1,.2)]
    r=min((minimize(f,s,method='Nelder-Mead',options=dict(maxiter=8000,xatol=1e-8,fatol=1e-12)) for s in st),key=lambda r:r.fun)
    base=np.sqrt((lres(X)**2).mean()); return r,base
if __name__=="__main__":
   for fn in ('big_c0.txt','big_c6.txt'):
      D=np.loadtxt(fn); print(fn, len(D))
      r,b=fit(D); print("  all, Δ locked: rms %.5f (smooth only %.4f) e0 %s scale %.3f"%(r.fun,b,(r.x[:2]%1).round(3),r.x[-1]))
      r,b=fit(D,False); print("  all, Δ free : rms %.5f Δ %s scale %.3f"%(r.fun,r.x[2:4].round(5),r.x[-1]))
      for a in range(0,len(D)-29,22):
          r,b=fit(D[a:a+30]); print("  n %4d-%4d scale %.3f rms %.5f e0 %s"%(D[a,0],D[a+29,0],r.x[-1],r.fun,(r.x[:2]%1).round(3)))
