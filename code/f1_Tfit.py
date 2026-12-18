import numpy as np
from scipy.optimize import minimize
import f1_big_fit as B
def phase(fn):
    D=np.loadtxt(fn); ns=D[:,0]; X=D[:,1:]; j=(ns-ns[0])/12; A=np.c_[ns,np.ones_like(ns),1/ns]
    def f(p):
        P=np.array([B.pt(p+jj*B.Dth,1.0) for jj in j]); F=np.c_[P,A]
        return np.sqrt(((X-F@np.linalg.lstsq(F,X,rcond=None)[0])**2).mean())   # K free as a check
    def g(p):
        P=np.array([B.pt(p+jj*B.Dth,1.0) for jj in j]); Y=X-P
        return np.sqrt(((Y-A@np.linalg.lstsq(A,Y,rcond=None)[0])**2).mean())
    r=min((minimize(g,[a,b],method='Nelder-Mead',options=dict(xatol=1e-8,fatol=1e-12)) for a in np.arange(0,1,.2) for b in np.arange(0,1,.2)),key=lambda r:r.fun)
    return r.x%1, r.fun
e00,_=phase('T_0_0.txt'); print("aligned e0",e00.round(4))
diag2bn={(1,-1):(1,0),(2,-2):(2,0),(1,1):(0,1),(2,0):(1,1),(3,-1):(2,1)}
old=np.load('bn23_T.npy')
for ex,bn in diag2bn.items():
    e,rms=phase(f'T_{ex[0]}_{ex[1]}.txt'); T=(e-e00)%1
    o=[r[2:] for r in old if tuple(r[:2].astype(int))==bn][0]
    print("BN",bn,"T exact (f1,f2)",T.round(4),"swapped",T[::-1].round(4),"| sample-based (perm 1,0)",np.round(o,3),"rms %.4f"%rms)
