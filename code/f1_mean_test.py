"""Test of the BN Sec 4.5 heuristic (100) via UNcentred facet means.
(100) => the discrete Gaussian centre in raw height units is smooth (linear) in n,
so E[x_n] - ptilde(e_n) should be linear in n, where ptilde(e) = E_DG(e)[m] - e.
Theorem 1.2 (centred moments) does not predict E[x_n]; this is the new content."""
import numpy as np, itertools
from bn23_fit import fit, Q, PTS
def ptilde(e):
    d=PTS-e; w=np.exp(-np.pi*np.einsum('ij,jk,ik->i',d,Q,d)); w/=w.sum()
    return (w[:,None]*PTS).sum(0)-e
ns=[n for n in range(90,114)]
X=[];P=[];S=[]
for n in ns:
    Z=np.load(f'bn23_Z_n{n}.npy')*(-1)**n/4
    e,_=fit(n,(-1)**n)
    X.append(Z.mean(1)); S.append(Z.std(1)/np.sqrt(Z.shape[1])); P.append(ptilde(e))
X,P,S=map(np.array,(X,P,S)); ns=np.array(ns)
def resid(Y):
    A=np.c_[ns,np.ones_like(ns)]; out=[]
    for j in range(2):
        c,*_=np.linalg.lstsq(A,Y[:,j],rcond=None); out.append(Y[:,j]-A@c)
    return np.array(out).T
r0=resid(X); r1=resid(X-P); r2=resid(X+P)
chi=lambda r:((r/S)**2).sum()
print("dof ~",2*(len(ns)-2))
print("chi2 linear fit of raw means       :",round(chi(r0),1))
print("chi2 linear fit of means - ptilde  :",round(chi(r1),1),"  (heuristic (100))")
print("chi2 linear fit of means + ptilde  :",round(chi(r2),1),"  (wrong-sign control)")
print("typical se",S.mean(0).round(4)," ptilde amplitude",np.abs(P).max(0).round(3))
for n,a,b,s in zip(ns,r0,r1,S): print(n,n%6,a.round(3),b.round(3),s.round(3))
print("\n--- shared slope, separate intercept per n mod 6 (local gas offsets depend on alignment) ---")
def resid6(Y):
    A=np.c_[ns,(ns[:,None]%6==np.arange(6)).astype(float)]; out=[]
    for j in range(2):
        c,*_=np.linalg.lstsq(A,Y[:,j],rcond=None); out.append(Y[:,j]-A@c)
    return np.array(out).T
for lab,Y in (("raw",X),("minus ptilde (100)",X-P),("plus ptilde control",X+P)):
    print(f"{lab:22s} chi2 {chi(resid6(Y)):8.1f}  dof {2*(len(ns)-7)}")
r=resid6(X-P); print("rms resid (100):",np.sqrt((r**2).mean(0)).round(4),"  raw:",np.sqrt((resid6(X)**2).mean(0)).round(4))
for n,a,s in zip(ns,r,S): print(n,n%6,a.round(3),(a/s).round(1))
