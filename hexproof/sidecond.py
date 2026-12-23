"""Checks for the proof of side condition (G) and for the repaired item 3.
1 Fourier series on the inner oval. 2 coefficient inequalities (I1)-(I4) for .43<=tau<=1. 3 gas points: Z=min(mu_j,mu_k)>=0>L (x_j>=0), nu_i<U. 4 residue at al_i vanishes if e_j,e_k>=0."""
import numpy as np
from hexinv import Hx,AL,s_
from ineq import ser
def f(n,tau): return 1/(n*np.sinh(np.pi*n*tau))
R=lambda h,u:sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u))) for k in range(3)); l=lambda h,k,u:np.log(abs(h.E(AL[k],u)))
NS=[n for n in range(1,40)]
for tau in (.5,.86,1.):
    h=Hx(tau,.1); th=np.linspace(0,2,801); u=th+1j*tau/2
    r=2*sum(np.cos(3*np.pi*m*(th-1/6))/(m*np.sinh(1.5*np.pi*m*tau)) for m in (1,3,5,7,9)); g=lambda ph:2*sum(f(n,tau)*np.sin(np.pi*n/3)*np.sin(2*np.pi*n*(1/6-ph)) for n in NS)
    print("RES 1 tau",tau,"max dev log|R| %.1e, l_2-l_1 %.1e"%(abs(r-R(h,u)).max(),abs(g(th-1/6)-(l(h,1,u)-l(h,0,u))).max()))
T=np.linspace(.43,1,200)
I1=[1/np.sinh(np.pi*t)-sum(n*n/np.sinh(np.pi*n*t) for n in NS[1:] if n%3) for t in T]; I2=[1/np.sinh(1.5*np.pi*t)-sum(m*m/np.sinh(1.5*np.pi*m*t) for m in (3,5,7,9,11)) for t in T]; I3=[.5/np.sinh(np.pi*t)-sum(1/np.sinh(np.pi*n*t) for n in NS[1:] if n%3) for t in T]
print("RES 2 min I1 %.2e I2 %.2e I3 %.2e (all must be >0)"%(min(I1),min(I2),min(I3)))
rng=np.random.default_rng(1)
for tau in (.5,.7,.86,1.):
    h=Hx(tau,.1); Y,X,_=ser(tau,.5); M,X=Y,-X; u=np.linspace(0,2,2401)[:-1]+1j*tau/2; RR=R(h,u); LL=[l(h,k,u) for k in range(3)]; n=0; a=[9,9]
    while n<150:
        x=np.sort(rng.uniform(-1,1,3)); x[1]=-x[0]-x[2]
        if not(x[0]<x[1]<x[2]) or x[1]<0 or -x[0]>1: continue
        F=RR+sum(x[k]*LL[k] for k in range(3)); d=F-np.roll(F,1)>0; mx=[i for i in range(2400) if d[i] and not d[(i+1)%2400]]; mn=[i for i in range(2400) if not d[i] and d[(i+1)%2400]]
        if len(mx)!=3: continue
        n+=1; a[0]=min(a[0],min(F[i] for i in mx)); a[1]=min(a[1],M+abs(x[0])*X-max(F[i] for i in mn))
    print("RES 3 tau",tau,"gas points",n,"min of the three maxima %.4f (>=0)  min U-largest minimum %.4f (>0)"%tuple(a))
h=Hx(.8,.1); w=(0,0,-1)
for e in ((-5,1,2),(-9,0,7),(-6,4,0),(-5,-1,4),(-7,8,-3)):
    b=tuple(w[k]-e[k] for k in range(3)); z=AL[0]+.15*np.exp(2j*np.pi*(np.arange(256)+.5)/256); d=lambda n:float(np.dot(n,AL)); v=h.th(h.t+z+d(w))*h.th(-h.t+z-d(b))
    for k in range(3): v=v*h.E(AL[k],z)**float(e[k])
    print("RES 4 exponents",e,"sum b",sum(b),"|residue|/max|integrand| %.1e"%(abs((v*(z-AL[0])).mean())/abs(v*(z-AL[0])).max()))
