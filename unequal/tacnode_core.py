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
