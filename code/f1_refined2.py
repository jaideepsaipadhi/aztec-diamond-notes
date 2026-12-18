"""Refined partition functions Z_{N,m}/Z_N = P(facet heights = lattice point m) from the exact characteristic function
on a 2D t-grid (|t|<3, Gaussian taper), then the (100) coefficients: log Z_{N,m} = const + ½ mᵀF2''m + F1'·m."""
import numpy as np, itertools
from scipy.optimize import least_squares
d=np.loadtxt('cf192b.txt'); K=8; L0=d[(d[:,0]==0)&(d[:,1]==0)][0,2]
T={}
for k1,k2,re,im in d:
    v=np.exp((re-L0)+1j*im); T[(int(k1),int(k2))]=v; T[(-int(k1),-int(k2))]=np.conj(v)
ks=np.array(sorted(T)); t=ks/K; ph=np.array([T[tuple(k)] for k in ks])
w=np.exp(-(t**2).sum(1)/(2*1.6**2))
mean=np.array([-47.153881093416,-47.307164914658])
def dens(y):   # smoothed density of Ytilde at point(s) y (2D)
    return np.real((ph*w)[None,:]*np.exp(-2j*np.pi*(y@t.T))).sum(1)/K**2
# locate lattice: maximise density near the mean
g=np.array(list(itertools.product(np.linspace(-1,1,81),repeat=2)))+mean
f=dens(g); y0=g[np.argmax(f)]
print("main peak at",y0.round(3))
P={}
for m in itertools.product(range(-2,3),repeat=2):
    cell=y0+np.array(m)+np.array(list(itertools.product(np.linspace(-.5,.5,21)[:-1]+.025,repeat=2)))
    P[m]=dens(cell).sum()*(0.05**2)
tot=sum(P.values()); print("sum over 5x5 cells %.5f"%tot)
for m in P:
    if P[m]>3e-4: print(m,"%.4e"%P[m])
use=[m for m in P if P[m]>1e-3]
def res(x):
    Q=np.array([[x[0],x[1]],[x[1],x[2]]]); e=x[3:5]
    lp=np.array([-np.pi*(np.array(m)-e)@Q@(np.array(m)-e) for m in use]); lp-=np.log(np.exp(lp).sum())
    return lp-np.log([P[m]/tot for m in use])
f=least_squares(res,[1.5,-0.4,1.5,0,0]); Qf=np.array([[f.x[0],f.x[1]],[f.x[1],f.x[2]]]); ef=f.x[3:5]
ImB=np.load('bn23_theory.npy')[0]
print("used cells",use)
print("Q fitted",Qf.round(4).tolist(),"  theory inv(ImB)",np.linalg.inv(ImB).round(4).tolist())
print("e fitted (mod 1)",(ef%1).round(4),"  fit-free prediction (0.7662, 0.1486)")
