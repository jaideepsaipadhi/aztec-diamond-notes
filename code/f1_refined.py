"""Refined partition functions Z_{N,m} (facet heights fixed) from the exact 2D characteristic function of the two
facet-window heights (f1cf.c), and the (100)-expansion coefficients: log Z_{N,m} - log Z_{N,0} = ½ mᵀF2'' m + F1'·m (+ const)."""
import numpy as np, itertools
from scipy.optimize import minimize, least_squares
d=np.loadtxt('cf192.txt'); K=32
phi=np.zeros((K,K),complex); L0=d[0,2]
for k1,k2,re,im in d: phi[int(k1),int(k2)]=np.exp((re-L0)+1j*im)
ks=np.arange(K)/K
def pm(c):
    ph=phi*np.exp(-2j*np.pi*(ks[:,None]*c[0]+ks[None,:]*c[1]))
    return np.real(np.fft.fft2(ph))/K**2
# choose lattice offset c maximising the largest bin (least leakage)
best=max(((pm(c).max(),tuple(c)) for c in itertools.product(np.linspace(0,1,41,endpoint=False),repeat=2)))
c=np.array(best[1]); 
r=minimize(lambda c: -pm(c).max(), c, method='Nelder-Mead'); c=r.x
p=pm(c); j0=np.unravel_index(np.argmax(p),p.shape)
print("lattice offset c=",c.round(4),"P(0)=%.5f total %.6f"%(p.max(),p.sum()))
ms=[(a,b) for a in range(-2,3) for b in range(-2,3)]
P={m:p[(j0[0]+m[0])%K,(j0[1]+m[1])%K] for m in ms}
for m in ms:
    if P[m]>1e-6: print(m,"%.3e"%P[m])
use=[m for m in ms if P[m]>2e-5]
def res(x):
    Q=np.array([[x[0],x[1]],[x[1],x[2]]]); e=x[3:5]
    lp=np.array([-np.pi*(np.array(m)-e)@Q@(np.array(m)-e) for m in use]); lp-=np.log(np.exp(lp).sum())
    return lp-np.log([P[m] for m in use])
f=least_squares(res,[1.5,-0.4,1.5,0,0])
Qf=np.array([[f.x[0],f.x[1]],[f.x[1],f.x[2]]]); ef=f.x[3:5]
ImB=np.load('bn23_theory.npy')[0]
print("F2'' = -2πQ: fitted Q =",Qf.round(4).tolist()," theory inv(ImB) =",np.linalg.inv(ImB).round(4).tolist())
print("F1'  = 2πQ e: fitted e =",(ef%1).round(4),"  fit-free BN prediction e(192) = (0.7662, 0.1486)")
print("F1' fitted =",(2*np.pi*Qf@ef).round(4),"(depends on the integer labelling of m; e mod 1 is the invariant)")
