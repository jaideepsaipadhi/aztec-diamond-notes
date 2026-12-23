"""Shapes with two equal smaller half-widths near the threshold: F(m+s) = f0+f1 s+f3 s^3/6, m = 1/3. xi = -2 f1/f3^(1/3), h = f3^(-1/3)/e1.
Prediction: sum_n W_{nn} -> F2(xi);  sum_n W_{n+1,n} -> h e^{-2 f0} q(xi) F2(xi);  sum_n W_{n,n+1} -> h e^{2 f0} q(xi) F2(xi).  (f0 = 0 for equal b's)"""
import sys; sys.argv=['x','.4']
from special import *; import special as Sp
from onegas_weight import tab
from scipy.special import airy
x_,w_=np.polynomial.legendre.leggauss(60)
def F2q(xi):
    x=xi+(x_+1)*8; w=w_*8; A,Ap=airy(x)[:2]; d=x[:,None]-x[None,:]+np.eye(60); K=(A[:,None]*Ap[None,:]-Ap[:,None]*A[None,:])/d; np.fill_diagonal(K,Ap**2-x*A**2); r=np.sqrt(w); B=np.eye(60)-r[:,None]*K*r[None,:]; a0,ap0=airy(xi)[:2]; kx=(a0*Ap-ap0*A)/(xi-x); rho=np.linalg.solve(B,r*A)/r; return np.linalg.det(B),a0+(kx*w*rho).sum()
def coeff(a,ta):
    F,l,D=tab(a,ta,2400); return F[400],D(F)[400],D(D(D(F)))[400]
for ta,bs in ((.4,0.5777899),(.3,0.5313806),(.6,.69676)):
    Sp.tau=ta; e1=abs(P3.eh(np.array([1.+0j]),ta))[0]; lo,hi=bs-.002,bs+.002; s0=np.sign(coeff((lo,lo,1.),ta)[1])
    for _ in range(40): m=(lo+hi)/2; lo,hi=(m,hi) if np.sign(coeff((m,m,1.),ta)[1])==s0 else (lo,m)
    db=(coeff((hi+1e-4,)*2+(1.,),ta)[1]-coeff((hi-1e-4,)*2+(1.,),ta)[1])/2e-4; f3=coeff((hi,hi,1.),ta)[2]
    for xi0,asym in ((2.,0.),(0.,0.),(-1.5,0.),(-3.,0.),(-4.5,0.),(-1.5,.004)):
        o=[]
        for N in (100,400,1600):
            b=hi-xi0*(f3*N)**(1/3)/(2*db*N); a=((b+asym*20/N)*N,(b-asym*20/N)*N,float(N)); f0,f1,f3N=coeff(a,ta); xi=-2*f1/f3N**(1/3); h=f3N**(-1/3)/e1; W=Wtab(a,sg=min(.08,.35*(40/N)**(1/3)*.4),n=301,J1=6).real; S=lambda j:sum(W[i,k] for i in range(6) for k in range(6) if i-k==j); F_,q=F2q(xi); o.append((S(0)/F_,S(1)/(h*np.exp(-2*f0)*q*F_),S(-1)/(h*np.exp(2*f0)*q*F_)))
        print("tau",ta,"xi %.2f"%xi,"f0 %.2f"%f0,"F2 %.4f q %.4f h q %.4f"%(F_,q,h*q),"| ratios computed/predicted, N=100,400,1600: j=0:"," ".join("%.4f"%v[0] for v in o),"| j=1:"," ".join("%.4f"%v[1] for v in o),"| j=-1:"," ".join("%.4f"%v[2] for v in o),flush=True)
