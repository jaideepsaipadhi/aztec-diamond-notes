"""kappa = |int_{O_1} nu / ((1/2 pi i) oint_cut nu)|, nu = the odd holomorphic differential of the double cover of E branched at c0, conj c0: nu = th1(u-e)/sqrt(th1(u-c0)th1(u-conj c0)) du, 2e = c0+conj c0 (a half period added; the right one is single valued on O with two lifts).
Compared with q/2 of g2pred and with the curvature from W_j."""
import sys; sys.argv=['x']
import numpy as np
from genus2 import *
def t1(u,tau,K=14): q=np.exp(-np.pi*tau); n=np.arange(K); c=(-1.)**n*2*q**((n+.5)**2); m=(2*n+1)*np.pi; return (c*np.sin(m*np.asarray(u,complex)[...,None])).sum(-1)
def track(z2):   # continuous square root along a path
    r=np.sqrt(z2); s=np.cumprod(np.concatenate([[1],np.where((r[1:]*np.conj(r[:-1])).real<0,-1,1)])); return r*s
def kappa(c0,tau,n=20001):
    out=[]
    for half in (0,.5,.5j*tau,.5+.5j*tau):
        e=c0.real+half; f=lambda u:t1(u-e,tau)**2/(t1(u-c0,tau)*t1(u-np.conj(c0),tau))
        x=np.linspace(0,1,n)[1:-1]; x=.5*(1-np.cos(np.pi*x)); u=c0.real+x+.5j*tau; g=track(f(u)*(np.exp(2j*np.pi*0*x))); mult=f(c0.real+1+.3+.5j*tau)/f(c0.real+.3+.5j*tau)
        A=np.trapezoid(g,x); y=c0.imag; ph=np.linspace(0,np.pi,n)[1:-1]; v=tau/2-(tau/2-y)*np.cos(ph); w=c0.real+1j*v; G=track(f(w)*np.sin(ph)**2)/np.sin(ph)*np.sin(ph)  # f ~ 1/sin^2 at the ends
        B=np.trapezoid(track(f(w)*np.sin(ph)**2),ph)*(tau/2-y)*1j; out.append((half,abs(A/(2*B/(2j*np.pi))),abs((A*np.conj(B)).imag/abs(A*B)),abs(mult-1)))
    return out
if __name__=="__main__":
    from g2pred import full
    for tau,a,num in ((.4,(12,12,8),9.37034),(.3,(12,12,7),11.5987),(.6,(20,20,14),6.4564)):
        g=G2(tau); P=g.solve(a)[0][1]; r=full(tau,a); c0=[complex(v,w) for v,w in r['c0']]; c=[z for z in c0][0]; print("tau",tau,a,"c0",c,"| q/2 (g2pred) %.5f | curvature of log W (large size) %.5f"%(r['q']/2,num))
        for h,k,im,mu in kappa(c,tau): print("     half period",h,"kappa %.5f  kappa/2 %.5f  | period 1 of nu^2: %.0e"%(k,k/2,mu))
