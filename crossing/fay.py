"""(1) S_z(x,y) - S_z(x,sw)S_z(sb,y)/S_z(sb,sw) = S_{z+sw-sb}(x,y) * c(x)/c(y),  S_z(x,y)=theta(z+y-x)/(theta(z)E(x,y)),  c(x)=E(x,sb)/E(x,sw).
(2) leading asymptotics before the crossing: |K^-1(b,w)| ~ (1/(2 pi n)) |theta(z+sw-sb)/(theta(z)E(sb,sw))| * |pref| e^{n(..)}/sqrt(|Lb''(sb) Lw''(sw)|), z=-t+n(g-B1)."""
import numpy as np, hp
from flint import arb,ctx
from fock import *
from aztec import P,C,rate
rng=np.random.default_rng(0); err=0
for _ in range(200):
    f=F(rng.uniform(.4,1.5),(0,.25,.5,.75),0.); z,sb,sw=rng.random(3); x,y=rng.random(2)+1j*rng.uniform(-.15,.15,2); S=lambda z,x,y: f.th(z+y-x)/(f.th(z)*f.E(x,y))
    l=S(z,x,y)-S(z,x,sw)*S(z,sb,y)/S(z,sb,sw); r=S(z+sw-sb,x,y)*f.E(x,sb)/f.E(x,sw)*f.E(y,sw)/f.E(y,sb); err=max(err,abs(l-r)/(abs(l)+abs(r)))
print("Fay identity, max relative error over 200 random cases %.1e"%err)
from scipy.optimize import brentq
for k in P:
    f=F(*P[k]); A=(f.a,f.b,f.g,f.b2)
    for n in (32,64,128):
        Z=hp.solve((k,n,0)); ctx.prec=200; o=[]
        for (p,r),(re,_) in zip(C,Z):
            if rate(f,p,r)['direct']: continue
            b=(round(2*n*p)-1,2*n+1); w=(0,round(2*n*(1-r))); eb,ew=f.ex(*b,n),f.ex(*w,n)
            phb=lambda u: -sum(e*np.log(abs(f.E(x,u))) for x,e in zip(A,eb) if e); phw=lambda u: sum(e*np.log(abs(f.E(x,u))) for x,e in zip(A,ew) if e); h=1e-4
            sb=brentq(lambda u:phb(u+h)-phb(u-h),f.a+1e-3,f.g-1e-3); sw=brentq(lambda u:phw(u+h)-phw(u-h),f.b2-1+1e-3,f.b-1e-3)
            d2=lambda g,u:(g(u+h)-2*g(u)+g(u-h))/h**2
            z=-f.t+n*(f.g-f.b); pred=f.th(z+sw-sb)/(f.th(z)*f.E(sb,sw))*f.th(f.t+sw+f.d(*w))*f.th(-f.t+sb-f.d(*b))/(2*np.pi*np.sqrt(abs(d2(phb,sb)*d2(phw,sw))))
            o.append(abs(float(arb(re)/(arb(phb(sb)+phw(sw))).exp()))/abs(pred)-1)
        print(k,n,"K^-1/prediction - 1:",' '.join('%+.4f'%x for x in o),flush=True)
