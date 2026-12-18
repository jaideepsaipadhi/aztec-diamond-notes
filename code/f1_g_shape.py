"""Shape of the extra term g(e) along the trajectory e_n = e0 + j*Delta, compared harmonic by harmonic
with the discrete-Gaussian mean term p~(e). If g = d p~/d(log scale) (a modulus renormalisation),
the harmonic ratios g_h/p_h grow like h^2."""
import numpy as np
from scipy.optimize import minimize
import f1_big_fit as B
fr=0.0463
for fn in ('big_c0.txt','big_c6.txt'):
    D=np.loadtxt(fn); ns=D[:,0]; X=D[:,1:]; j=(ns-ns[0])/12
    A=np.c_[ns,np.ones_like(ns),1/ns]
    lr=lambda Y: np.array([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)]).T
    f=lambda p: np.sqrt((lr(X-np.array([B.pt(p+jj*B.Dth,1.0) for jj in j]))**2).mean())
    r=min((minimize(f,[a,b],method='Nelder-Mead') for a in np.arange(0,1,.25) for b in np.arange(0,1,.25)),key=lambda r:r.fun)
    P=np.array([B.pt(r.x+jj*B.Dth,1.0) for jj in j]); g=lr(X-P)
    H=5; F=np.c_[np.concatenate([np.c_[np.cos(2*np.pi*h*fr*j),np.sin(2*np.pi*h*fr*j)] for h in range(1,H+1)],1),A]
    cg=np.linalg.lstsq(F,g,rcond=None)[0]; cp=np.linalg.lstsq(F,P,rcond=None)[0]
    print(fn,"e0",(r.x%1).round(3))
    for h in range(H):
        zg=cg[2*h]+1j*cg[2*h+1]; zp=cp[2*h]+1j*cp[2*h+1]
        print("  h=%d |p_h|=%s |g_h|=%s  g_h/p_h=%s"%(h+1,np.abs(zp).round(4),np.abs(zg).round(4),np.round(zg/zp,3)))
