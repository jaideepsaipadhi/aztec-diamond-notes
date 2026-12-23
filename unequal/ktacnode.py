"""Second unpaired path at the exceptional shapes. Buckingham-Liechty (arXiv:1709.07141): ratio of consecutive sectors given by U_k. In our normalisation
 sector(k+1)/sector(k) -> h^(2k+1) e^{-2 f0} 4^k i U_k(xi),  i U_0 = q,  4 i U_1 = (q'^2-xi q^2-q^4)/q = (log F_2)'/q."""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): 
    import tacnode_core as T
from tacnode_core import *
for ta,bs in ((.4,0.5777899),(.6,.69676),(.8,.80655)):
    Sp.tau=ta; e1=abs(P3.eh(np.array([1.+0j]),ta))[0]; lo,hi=bs-.002,bs+.002; s0=np.sign(coeff((lo,lo,1.),ta)[1])
    for _ in range(40): m=(lo+hi)/2; lo,hi=(m,hi) if np.sign(coeff((m,m,1.),ta)[1])==s0 else (lo,m)
    db=(coeff((hi+1e-4,)*2+(1.,),ta)[1]-coeff((hi-1e-4,)*2+(1.,),ta)[1])/2e-4; f3=coeff((hi,hi,1.),ta)[2]
    for xi0 in (1.,0.,-1.):
        o=[]
        for N in (50,100,200):
            b=hi-xi0*(f3*N)**(1/3)/(2*db*N); a=(b*N,b*N,float(N)); f0,f1,f3N=coeff(a,ta); xi=-2*f1/f3N**(1/3); h=f3N**(-1/3)/e1; W=Wtab(a,sg=.08,n=201,J1=6).real; S=lambda j:sum(W[i,k] for i in range(5) for k in range(5) if i-k==j); d=1e-3; F0,q=F2q(xi); dl=(np.log(F2q(xi+d)[0])-np.log(F2q(xi-d)[0]))/(2*d); o.append((S(1)/S(0)/(h*q),S(2)/S(1)/(h**3*dl/q)))
        print("tau",ta,"xi %.1f"%xi,"| computed/predicted, N=50,100,200: sector 1 / sector 0:"," ".join("%.4f"%v[0] for v in o),"| sector 2 / sector 1:"," ".join("%.4f"%v[1] for v in o),"| S2 %.0e"%S(2),flush=True)
