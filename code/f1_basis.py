import numpy as np, itertools
from scipy.optimize import minimize
from bn23_fit import Q as Q0
ns=np.arange(96,481,12); j=(ns-96)/12
X=np.array([[np.load(f'f1d_n{n}.npy',allow_pickle=True).item()[f'{k}_24'] for k in ('f1','f2')] for n in ns])
PTS=np.array(list(itertools.product(range(-6,7),repeat=2)))
def lres(Y):
    A=np.vander(j,3); return np.concatenate([Y[:,c]-A@np.linalg.lstsq(A,Y[:,c],rcond=None)[0] for c in range(2)])
Dth=np.array([0.0463,0.0461])
out=[]
for U in itertools.product((-1,0,1),repeat=4):
    U=np.array(U).reshape(2,2)
    if round(abs(np.linalg.det(U)))!=1: continue
    Ui=np.linalg.inv(U); Q=Ui.T@Q0@Ui; D=U@Dth   # window coords x = U z
    def pt(e):
        d=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum(); return (w[:,None]*PTS).sum(0)-e
    f=lambda e0: np.sqrt((lres(X-np.array([pt(e0+jj*D) for jj in j]))**2).mean())
    best=min((minimize(f,[a,b],method='Nelder-Mead') for a in np.arange(0,1,.25) for b in np.arange(0,1,.25)),key=lambda r:r.fun)
    out.append((best.fun,U.tolist(),best.x%1))
for r in sorted(out,key=lambda t:t[0])[:5]: print(round(r[0],4),r[1],np.round(r[2],3))
