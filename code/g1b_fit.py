import numpy as np, pickle
from scipy.optimize import minimize
d=pickle.load(open('g1b.pkl','rb')); q=1/d['B'].imag[0,0]
PTS=np.arange(-8,9)
def pt(e,k=1.0):
    e=e%1; w=np.exp(-np.pi*k*q*(PTS-e)**2); w/=w.sum(); return (w*PTS).sum()-e
D=np.loadtxt('g1b_means.txt'); ns=D[:,0]; j=(ns-96)/12; A=np.c_[ns,np.ones_like(ns),1/ns]
for col in (1,2):
    X=D[:,col]
    base=np.sqrt(((X-A@np.linalg.lstsq(A,X,rcond=None)[0])**2).mean())
    def f(p,Dl=None):
        Dv=p[1] if Dl is None else Dl
        Y=X-np.array([pt(p[0]+jj*Dv,p[-1] if len(p)>2 else 1.0) for jj in j]); return np.sqrt(((Y-A@np.linalg.lstsq(A,Y,rcond=None)[0])**2).mean())
    for Dth in (3*0.08182, -3*0.08182):
        r=min((minimize(lambda p: f(p,Dth),[a],method='Nelder-Mead') for a in np.arange(0,1,.1)),key=lambda r:r.fun)
        print("col",col,"smooth-only %.4f"%base,"Δ=%.4f"%Dth,"e0 %.4f rms %.5f"%(r.x[0]%1,r.fun))
    r=min((minimize(lambda p: f(p),[a,b],method='Nelder-Mead') for a in np.arange(0,1,.1) for b in (0.2455,0.7545)),key=lambda r:r.fun)
    print("   free Δ: e0 %.4f Δ %.5f rms %.5f"%(r.x[0]%1,r.x[1]%1,r.fun))
