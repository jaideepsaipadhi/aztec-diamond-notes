"""Interval arithmetic for Theorem Y. r=e^{-2 pi/(3 tau)}, L=log 1/r, c=cos(2 pi v/tau), l_k=log|1-r^k e^{2 pi i v/tau}|.
D0 = 3L/4 - l_0 - 2 sum_j (-1)^j l_{3j};  d1 = L/4 - sum_{k odd,3 not| k} l_k + sum_{k even,3 not| k} l_k;  X_ as in ../hexproof.
To show: g(c) = 2(1-c) d/dc[a_i D0-(a_j+a_k) d1+(a_k/2) X_] > 0 on -1<=c<=1 for (a_i,a_j,a_k)=(1,1,ka-1),(1,ka-1,1),(ka-1,1,1), ka=D0/d1 at c=-1. (v=1/2*tau is c=-1.)"""
import sys,numpy as np
sys.argv=['x']
from blind import Hx
from flint import arb,ctx
ctx.prec=80; K=9
ck=lambda k:2 if k%3==0 else -1
e0=lambda k:(0 if k%3 else -2*(-1)**(k//3)); e1=lambda k:0 if k%3==0 else (-1 if k%2 else 1)     # coefficients of l_k in D0,d1
ln=lambda x:x.log()
def ball(lo,hi): return arb((lo+hi)/2,(hi-lo)/2*1.0000001+1e-15)
def kappa(r):
    L=-ln(r); t=arb(0,4*float(r.upper())**K); return (3*L/4-arb(2).log()+sum(e0(k)*ln(1+r**k) for k in range(1,K))+t)/(L/4+sum(e1(k)*ln(1+r**k) for k in range(1,K))+t)
def g(which):
    def f(r,c):
        ka=kappa(r); a=((1,1,ka-1),(1,ka-1,1),(ka-1,1,1))[which]; R=[None]+[r**k/((c-r**k)**2+1-c*c if False else 1-2*r**k*c+r**(2*k)) for k in range(1,K)]
        S=lambda e:sum(e(k)*R[k] for k in range(1,K)); w=2*(1-c)
        lead=a[0]-a[2]/2; tot=lead-w*(a[0]*S(e0)-(a[1]+a[2])*S(e1)+a[2]/2*S(ck)); return tot-60*r**K
    return f
def prove(fun,box,depth=0):
    if fun(*[ball(*b) for b in box])>0: return True
    if depth>34: return False
    w=[(box[0][1]-box[0][0])/box[0][0],box[1][1]-box[1][0]]; i=0 if w[0]>w[1] else 1; lo,hi=box[i]; m=(lo*hi)**.5 if i==0 else (lo+hi)/2; return all(prove(fun,box[:i]+[q]+box[i+1:],depth+1) for q in ((lo,m),(m,hi)))
# series check
for tau in (.3,.8):
    h=Hx(tau,0.); r=np.exp(-2*np.pi/3/tau); L=-np.log(r)
    for y in (.13,.5):
        l=lambda k:np.log(abs(1-r**k*np.exp(2j*np.pi*y))); lg=lambda x:np.log(abs(h.Eh(x,1j*tau*y))); print("RES series tau",tau,"%.0e %.0e"%(abs(lg(1.)-lg(0.)-(3*L/4-l(0)+sum(e0(k)*l(k) for k in range(1,40)))),abs(lg(2/3)-lg(1/3+0)-(L/4+sum(e1(k)*l(k) for k in range(1,40))))))
rm=float(np.exp(-2*np.pi/3/.95)); 
for w in range(3): print("RES case",w,"g>0 for 1e-8<=r<=r(tau=.95):",prove(g(w),[(1e-8,rm*1.000001),(-1.,1.)]),flush=True)
print("RES 2<kappa<3 there:",all((kappa(ball(a,b))>2) and (kappa(ball(a,b))<3) for a,b in zip(np.geomspace(1e-8,rm*1.01,4000)[:-1],np.geomspace(1e-8,rm*1.01,4000)[1:])))
