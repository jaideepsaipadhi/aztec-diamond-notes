import numpy as np, pickle, itertools
from scipy.optimize import minimize
d=pickle.load(open('g2b.pkl','rb')); Q=np.linalg.inv(d['B'].imag); P=pickle.load(open('g2b_pred.pkl','rb'))['pred']
PTS=np.array(list(itertools.product(range(-6,7),repeat=2)))
def pt(e,Qm):
    e=np.asarray(e)%1; dd=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',dd,Qm,dd)); w/=w.sum(); return (w[:,None]*PTS).sum(0)-e
wrap=lambda x:(x+.5)%1-.5
def phase(fn,Dl,perm):
    D=np.loadtxt(fn); ns=D[:,0]; X=D[:,1:][:,list(perm)]; j=(ns-ns[0])/12; A=np.c_[ns,np.ones_like(ns),1/ns]
    Qm=Q
    def g(p):
        Y=X-np.array([pt(p+jj*Dl,Qm) for jj in j]); return np.sqrt(((Y-A@np.linalg.lstsq(A,Y,rcond=None)[0])**2).mean())
    r=min((minimize(g,[a,b],method='Nelder-Mead',options=dict(xatol=1e-8,fatol=1e-12)) for a in np.arange(0,1,.2) for b in np.arange(0,1,.2)),key=lambda r:r.fun)
    return r.x%1,r.fun
L=d['L']; E=lambda *kk: sum(np.eye(10)[i] for i in kk)
q0,p0,qi,pi=pickle.load(open('g2b_pred.pkl','rb'))['labels']; V=(-L@(2*E(*q0)-3*E(*p0)))
for perm in ((0,1),(1,0)):
    for s in (1,-1):
        Dl=s*2*V
        out=[phase(f'g2b_al_{r}.txt',Dl,perm) for r in range(12)]
        meas={96+r:(s*o[0])%1 for r,o in enumerate(out)}
        err=np.array([wrap(meas[n]-P[n]) for n in range(96,108)])
        print("perm",perm,"sign",s,"fit rms",np.round([o[1] for o in out],4).max(),"| max |meas-pred| =",np.abs(err).max().round(4),"rms",np.sqrt((err**2).mean()).round(4))
        if np.abs(err).max()<0.05:
            for n in range(96,108): print("  ",n,"meas",meas[n].round(4),"pred",P[n].round(4))
