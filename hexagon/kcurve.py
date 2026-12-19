import numpy as np
from scipy.integrate import quad
def data(a1,a2):
    beta=(1+a1+a2)**3/(27*a1*a2)-1; Q=27*(1+beta)
    Pl=lambda z,l:3*(l-z-1)**2-Q*z
    roots=lambda z: np.roots([1,-3*(z+1),3*(z+1)**2-Q*z,-(z+1)**3])
    lam1=lambda z: max(roots(z),key=abs).real; f1=lambda z: 1/Pl(z,lam1(z))
    I=quad(f1,1,50,limit=400)[0]+quad(lambda t: f1(1/t)/t**2,1e-12,1/50,limit=400)[0]; c=1/(6*I)
    # b-period: |z|=1 on sheets 1 and 2 (two largest |lambda|)
    def integrand(t,s):
        z=np.exp(1j*t); r=sorted(roots(z),key=lambda x:-abs(x)); l=r[s]
        return 1j*z/Pl(z,l)
    tau=0
    for s in (0,1):
        tau+=c*(quad(lambda t: integrand(t,s).real,0,2*np.pi,limit=400)[0]+1j*quad(lambda t: integrand(t,s).imag,0,2*np.pi,limit=400)[0])
    zmax=1+2*beta+2*np.sqrt(beta*(1+beta)); AR1=c*quad(f1,1,zmax)[0]
    return dict(beta=beta,tau=tau,c=c,AR1=AR1)
if __name__=='__main__':
    for a in ((2.0,0.7),(0.6,1.8)): d=data(*a); print(a,d['tau'])
