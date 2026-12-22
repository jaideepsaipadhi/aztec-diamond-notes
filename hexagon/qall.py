# WARNING: wrong sign on one bounded-oval branch; use signfix.py (NOTES 12.39)
import numpy as np
from scipy.integrate import quad
from genE0 import analyse
from tcurve import setup
def qpoints(W):
    wh,wv=np.load(W+'.npy'); d=analyse(wh,wv); rr,c,pair,zmin,zmax=d['rr'],d['c'],d['pair'],d['zmin'],d['zmax']
    Wm,Pc,lr,Pl,cz=setup(wh,wv)
    def T(j,z):
        M=np.diag(np.array(wh[j%3],complex)); M[0,1]=wv[j%3][0]; M[1,2]=wv[j%3][1]; M[2,0]=z*wv[j%3][2]; return M
    def adj(M): return np.array([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(M,j,0),i,1)) for j in range(3)] for i in range(3)])
    f=lambda z,k: 1/Pl(z,rr(z)[k])
    zs=np.linspace(zmin*(1+1e-7),zmax*(1-1e-7),3001); out={}
    for s in range(3):
        Ws=lambda z,s=s: T(s,z)@T(s+1,z)@T(s+2,z)
        for kind in 'cr':
            for k in range(3):
                vals=[]
                for z in zs:
                    for b in pair:
                        l=rr(z)[b]; A=adj(l*np.eye(3)-Ws(z)); v=A[:,k] if kind=='c' else A[k,:]
                        vals.append((np.linalg.norm(v)/max(1,abs(l))**2,z,b))
                _,z0,b=min(vals)
                # refine
                from scipy.optimize import minimize_scalar
                g=lambda z: (lambda A: np.linalg.norm(A[:,k] if kind=='c' else A[k,:]))(adj(rr(z)[b]*np.eye(3)-Ws(z)))
                r=minimize_scalar(g,bounds=(max(zmin,z0-(zmax-zmin)/2000),min(zmax,z0+(zmax-zmin)/2000)),method='bounded'); z0=r.x
                D=c*quad(lambda u:f(u,b),z0,zmax,limit=500)[0]*(1 if b==pair[0] else -1)
                out[f"W{s}{kind}{k}"]=D
    return out
