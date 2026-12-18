"""Fit E[x_n] = smooth(n) + K p~(e0 + j Delta) with a free 2x2 matrix K."""
import numpy as np
from scipy.optimize import minimize
import f1_big_fit as B
for fn in ('big2_c0.txt','big2_c6.txt'):
    D=np.loadtxt(fn); ns=D[:,0]; X=D[:,1:]; j=(ns-ns[0])/12
    A=np.c_[ns,np.ones_like(ns),1/ns]
    def solve(e0):
        P=np.array([B.pt(e0+jj*B.Dth,1.0) for jj in j]); F=np.c_[P,A]
        co=np.linalg.lstsq(F,X,rcond=None)[0]; res=X-F@co; return np.sqrt((res**2).mean()),co[:2].T
    f=lambda e0: solve(e0)[0]
    r=min((minimize(f,[a,b],method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-10)) for a in np.arange(0,1,.2) for b in np.arange(0,1,.2)),key=lambda r:r.fun)
    rms,K=solve(r.x); print(fn,"rms %.5f e0 %s\n K=\n%s"%(rms,(r.x%1).round(3),K.round(3)))
