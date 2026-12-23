"""Same comparison with f_0 != 0 (nearly equal half-widths): a=(b+d,b-d,1)N, d ~ log N/N."""
from tacnode_core import *
for ta,b in ((.6,.69676),(.8,.80655)):
    Sp.tau=ta; e1=abs(P3.eh(np.array([1.+0j]),ta))[0]
    for c in (.05,-.05,.15,-.15):
        for N in (50,100,200):
            d=c*np.log(N); a=(b*N+d,b*N-d,float(N)); f0,f1,f3N=coeff(a,ta); xi=-2*f1/f3N**(1/3); h=f3N**(-1/3)/e1
            W=Wtab(a,sg=.08,n=201,J1=6).real; S=lambda j:sum(W[i,k] for i in range(5) for k in range(5) if i-k==j)
            e=1e-3; F0,q=F2q(xi); dl=(np.log(F2q(xi+e)[0])-np.log(F2q(xi-e)[0]))/(2*e)
            print("tau",ta,"c",c,"N",N,"f0 %.3f xi %.3f"%(f0,xi),"| S1/S0 obs/pred %.4f"%(S(1)/S(0)/(h*q*np.exp(-2*f0))),"| S-1/S0 %.4f"%(S(-1)/S(0)/(h*q*np.exp(2*f0))),"| S2/S1 %.4f"%(S(2)/S(1)/(h**3*dl/q*np.exp(-2*f0))),"| raw S1/S0 %.2e"%(S(1)/S(0)),flush=True)
