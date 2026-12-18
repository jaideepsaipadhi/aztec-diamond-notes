import sys; sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
import f1_big_fit as B
D=np.loadtxt('big_c0.txt'); ns=D[:,0]; X=D[:,1:]; j=(ns-ns[0])/12
A=np.c_[ns,np.ones_like(ns),1/ns]
lres=lambda Y: np.concatenate([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)])
for k in (0.7,0.8,0.83,0.9,1.0,1.2):
    f=lambda p: np.sqrt((lres(X-np.array([B.pt(p+jj*B.Dth,k) for jj in j]))**2).mean())
    r=min((minimize(f,[a,b],method='Nelder-Mead') for a in np.arange(0,1,.25) for b in np.arange(0,1,.25)),key=lambda r:r.fun)
    print(k, round(r.fun,4), (r.x%1).round(3))
