# WARNING: wrong sign on one bounded-oval branch; use signfix.py (NOTES 12.39)
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from genE0 import analyse
from tcurve import setup
def entry_zeros(W):
    wh,wv=np.load(W+'.npy'); d=analyse(wh,wv); rr,c,pair,zmin,zmax=d['rr'],d['c'],d['pair'],d['zmin'],d['zmax']
    Wm,Pc,lr,Pl,cz=setup(wh,wv)
    def T(j,z):
        M=np.diag(np.array(wh[j%3],complex)); M[0,1]=wv[j%3][0]; M[1,2]=wv[j%3][1]; M[2,0]=z*wv[j%3][2]; return M
    def adjent(M,i,j): return ((-1)**(i+j)*np.linalg.det(np.delete(np.delete(M,j,0),i,1))).real
    f=lambda z,k: 1/Pl(z,rr(z)[k])
    out={}
    zs=np.linspace(zmin*(1+1e-9),zmax*(1-1e-9),2001)
    for s in range(3):
        Ws=lambda z,s=s: T(s,z)@T(s+1,z)@T(s+2,z)
        for i in range(3):
            for j in range(3):
                found=[]
                for b in pair:
                    g=lambda z: adjent(rr(z)[b]*np.eye(3)-Ws(z),i,j)
                    v=np.array([g(z) for z in zs])
                    for n in np.where(np.sign(v[:-1])*np.sign(v[1:])<0)[0]:
                        z0=brentq(g,zs[n],zs[n+1],xtol=1e-14)
                        D=c*quad(lambda u:f(u,b),z0,zmax,limit=500)[0]*(1 if b==pair[0] else -1)
                        found.append(D)
                out[(s,i,j)]=found
    return out
if __name__=='__main__':
    import sys
    for W in sys.argv[1:]:
        o=entry_zeros(W); print(W,{k:np.round(v,5) for k,v in o.items()})
