"""Correctly signed bounded-oval points: u(Q)-u(B1) = -c*int_{z0}^{zmax} dz/P_lam on BOTH branches."""
import numpy as np, pickle, os, warnings
warnings.filterwarnings('ignore')
from scipy.integrate import quad
from genE0 import analyse
from tcurve import setup
from positions import positions
def signed(W):
    wh,wv=np.load(W+'.npy'); d=analyse(wh,wv); rr,c,pair,a,b=d['rr'],d['c'],d['pair'],d['zmin'],d['zmax']
    Wm,Pc,lr,Pl,cz=setup(wh,wv)
    def T(j,z):
        M=np.diag(np.array(wh[j%3],complex)); M[0,1]=wv[j%3][0]; M[1,2]=wv[j%3][1]; M[2,0]=z*wv[j%3][2]; return M
    m,h=(a+b)/2,(b-a)/2
    # z=m+h cos t removes the square-root endpoints
    def uB(z0,br):
        t0=np.arccos(np.clip((z0-m)/h,-1,1))
        g=lambda t: h*np.sin(t)/Pl(m+h*np.cos(t),rr(m+h*np.cos(t))[br])
        return -c*quad(g,1e-7,t0,limit=300)[0]
    adj=lambda M: np.array([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(M,j,0),i,1)) for j in range(3)] for i in range(3)])
    from scipy.optimize import minimize_scalar
    out={}
    ts=np.linspace(1e-4,np.pi-1e-4,1500)
    for s in range(3):
        cache=[]
        Ws=lambda z: T(s,z)@T(s+1,z)@T(s+2,z)
        F=lambda t,br: adj(rr(m+h*np.cos(t))[br]*np.eye(3)-Ws(m+h*np.cos(t)))
        AA={br:np.array([F(t,br) for t in ts]) for br in pair}
        for kind in 'cr':
            for k in range(3):
                best=None
                for br in pair:
                    v=np.linalg.norm(AA[br][:,:,k] if kind=='c' else AA[br][:,k,:],axis=1); n=int(np.argmin(v))
                    if best is None or v[n]<best[0]: best=(v[n],n,br)
                _,n,br=best
                g=lambda t: np.linalg.norm(F(t,br)[:,k] if kind=='c' else F(t,br)[k,:])
                t0=minimize_scalar(g,bounds=(ts[max(n-1,0)],ts[min(n+1,len(ts)-1)]),method='bounded',options=dict(xatol=1e-11)).x
                out[f"W{s}{kind}{k}"]=(uB(m+h*np.cos(t0),br),br,g(t0))
    return out,(uB(a,pair[0]),uB(a,pair[1]))
if __name__=='__main__':
    D={}
    for W in ('hexw2','hexw','hexw7'):
        q,per=signed(W); _,o=positions(W); D[W]=(q,o)
        print(W,"half-periods",np.round(per,6),"diff",round(per[0]-per[1],7),"max zero-resid %.1e"%max(v[2] for v in q.values()))
        print("   ",{k:(round(v[0],5),v[1]) for k,v in q.items() if k[1]=='0'})
        print("    Pinf",np.round(o['Pinf'],6),"P1",np.round(o['P1'],6),"P0",np.round(o['P0'],6))
    pickle.dump(D,open('signed.pkl','wb'))
