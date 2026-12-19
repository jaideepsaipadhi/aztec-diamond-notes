"""Exact real-oval Abel data on the transfer curve det(lam I - W(z)) = 0 for 3x3 weights (wh, wv)."""
import numpy as np, sys
from numpy.polynomial import polynomial as Pn
from scipy.integrate import quad
def setup(wh,wv):
    def T(j,z):
        M=np.diag(np.array(wh[j],complex)); M[0,1]=wv[j][0]; M[1,2]=wv[j][1]; M[2,0]=z*wv[j][2]; return M
    W=lambda z: T(0,z)@T(1,z)@T(2,z)
    # char poly coefficients in lam as polynomials in z (degree <=3): sample and fit
    zs=np.exp(2j*np.pi*np.arange(8)/8)*1.3
    C=np.array([np.poly(W(z)) for z in zs])            # rows: [1, c1(z), c2(z), c3(z)]
    cz=[np.real(np.polyfit(zs,C[:,i],4)) for i in range(4)]  # polys in z (highest first)
    cz=[np.where(abs(p)<1e-10,0,p) for p in cz]
    Pc=lambda z: np.array([np.polyval(p,z) for p in cz])      # lam^3 + c1 lam^2 + c2 lam + c3
    lamroots=lambda z: np.roots(Pc(z))
    def Pl(z,l):
        c=Pc(z); return 3*l**2+2*c[1]*l+c[2]
    return W,Pc,lamroots,Pl,cz
def real_roots(lamroots,z,tol=1e-9):
    r=lamroots(z); return np.sort(r[abs(r.imag)<tol*max(1,np.max(abs(r)))].real)

def ovals(wh,wv,verbose=False):
    W,Pc,lr,Pl,cz=setup(wh,wv)
    # special real z: 0, zeros of c3 (lam=0), branch points (discriminant in lam)
    c1,c2,c3=[np.poly1d(cz[i]) for i in (1,2,3)]
    disc=(18*c1*c2*c3-4*c1**3*c3+c1**2*c2**2-4*c2**3-27*c3**2)
    sp=[0.0]
    for p in (c3,disc):
        for r in np.roots(p.coeffs) if p.order>0 else []:
            if abs(r.imag)<1e-8: sp.append(float(r.real))
    sp=sorted(set(np.round(sp,12)))
    br=[s for s in sp if abs(disc(s))<1e-6*max(1,abs(s))**6]
    edges=[-np.inf]+sp+[np.inf]
    arcs=[]
    for a,b in zip(edges[:-1],edges[1:]):
        mid=(a+b)/2 if np.isfinite(a) and np.isfinite(b) else (b-1 if np.isfinite(b) else (a+1 if np.isfinite(a) else 0))
        if not np.isfinite(a) and not np.isfinite(b): mid=0
        rr=real_roots(lr,mid)
        for r in range(len(rr)):
            def lam(z,r=r): 
                q=real_roots(lr,z); return q[r] if len(q)==len(rr) else np.nan
            f=lambda z: 1/Pl(z,lam(z))
            # integral over (a,b) with substitution for infinite ends
            def integ(lo,hi):
                if np.isfinite(lo) and np.isfinite(hi): return quad(f,lo,hi,limit=500)[0]
                if np.isfinite(lo): return quad(f,lo,lo+1,limit=500)[0]+quad(lambda t: f(1/t)/t**2,1e-14,1/(lo+1) if lo+1>0 else 1,limit=500)[0] if lo+1>0 else None
                return None
            if np.isfinite(a) and np.isfinite(b): I=quad(f,a,b,limit=500)[0]
            elif np.isfinite(a):
                m=max(a,0)+1; I=quad(f,a,m,limit=500)[0]+quad(lambda t: f(1/t)/t**2,1e-13,1/m,limit=500)[0]
            elif np.isfinite(b):
                m=min(b,0)-1; I=quad(f,m,b,limit=500)[0]+quad(lambda t: f(1/t)/t**2,-1/m*-1 if False else 1/m,-1e-13,limit=500)[0]
            else: I=np.nan
            eps=1e-7
            la=lam(a+eps*max(1,abs(a))) if np.isfinite(a) else lam(-1e7)/(-1e7)
            lb=lam(b-eps*max(1,abs(b))) if np.isfinite(b) else lam(1e7)/1e7
            arcs.append(dict(a=a,b=b,r=r,I=I,la=la,lb=lb,lam=lam))
    return dict(W=W,Pc=Pc,lr=lr,Pl=Pl,sp=sp,br=br,arcs=arcs)
