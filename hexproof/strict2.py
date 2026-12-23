"""The two leftovers of strict.py: (a) zero count with a grid refined geometrically at the poles; (b) Jac T from the factorised derivative at 2e5 random points, and where the negative mesh cells sit."""
import numpy as np
from hexsurf import p_,q_
from hexinv import Hx
w=np.exp(2j*np.pi/3); rng=np.random.default_rng(1); eps=(1,-1,-1); de=(1,1,-1)
for tau,z in ((.3,.27),(.3,.637),(.6,.41),(1.,.9),(2.,.33)):
    h=Hx(tau,0.); S=lambda x,y:h.Th(z+(y-x)/2)/h.Eh(x,y); A=lambda u:np.array([eps[i]*S(p_[i],u) for i in range(3)]); B=lambda u:np.array([de[j]*S(u,q_[j]) for j in range(3)]); c={}
    for X,pp in ((A,p_),(B,q_)):
        g=np.geomspace(1e-9,.1,400); th=np.sort(np.concatenate([np.linspace(0,2,3001)[:-1]+1.7e-4]+[(p+s*g)%2 for p in pp for s in (1,-1)])); f0=np.real(X(th+0j))
        for _ in range(2000):
            r=rng.normal(size=3)*10**rng.uniform(-3,0,3); r[rng.integers(3)]=0; r[np.argmin(abs(r))]-=r.sum(); f=r@f0; s=np.append(f,-f[0]); n=int((s[1:]*s[:-1]<0).sum())-3; c[n]=c.get(n,0)+1
    u=2*rng.random(200000)+1j*tau/2*rng.random(200000); a,b=A(u),B(u); W=w**np.arange(3); wa=abs(W@a)**2-abs(W.conj()@a)**2; wb=abs(W@b)**2-abs(W.conj()@b)**2; J=abs((W@a)*(W@b))**2-abs((W.conj()@a)*(W.conj()@b))**2
    print("RES tau",tau,"z",z,"outer zeros",c,"| relative minima over 2e5 points: area_A %.1e area_B %.1e Jac %.1e"%((wa/(abs(a)**2).sum(0)).min(),(wb/(abs(b)**2).sum(0)).min(),(J/((abs(a)**2).sum(0)*(abs(b)**2).sum(0))).min()),flush=True)
