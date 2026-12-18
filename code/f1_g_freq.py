import sys; sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
import f1_big_fit as B
for fn in ('big_c0.txt','big_c6.txt'):
    D=np.loadtxt(fn); ns=D[:,0]; X=D[:,1:]; j=(ns-ns[0])/12
    A=np.c_[ns,np.ones_like(ns),1/ns]
    lr=lambda Y: np.array([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)]).T
    f=lambda p: np.sqrt((lr(X-np.array([B.pt(p+jj*B.Dth,1.0) for jj in j]))**2).mean())
    r=min((minimize(f,[a,b],method='Nelder-Mead') for a in np.arange(0,1,.25) for b in np.arange(0,1,.25)),key=lambda r:r.fun)
    res=lr(X-np.array([B.pt(r.x+jj*B.Dth,1.0) for jj in j]))
    def ff(fr,H=3):
        F=np.c_[np.concatenate([np.c_[np.sin(2*np.pi*h*fr*j),np.cos(2*np.pi*h*fr*j)] for h in range(1,H+1)],1),A]
        return np.sqrt((np.array([res[:,c]-F@np.linalg.lstsq(F,res[:,c],rcond=None)[0] for c in range(2)])**2).mean())
    ctrl=[ff(x) for x in np.random.default_rng(1).uniform(0.06,0.5,200)]
    print(fn,"resid %.4f | harmonics of e-frequency 0.0463: %.4f | random freq: median %.4f, 1%% %.4f"%(np.sqrt((res**2).mean()),ff(0.0463),np.median(ctrl),np.percentile(ctrl,1)))
    # scan
    frs=np.linspace(0.01,0.5,2000); v=[ff(x,1) for x in frs]; i=np.argsort(v)[:3]; print("   best single freqs",frs[i].round(4),np.array(v)[i].round(4))
