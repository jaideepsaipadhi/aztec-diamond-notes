"""F_b >= A on the whole straight loop through s_b when the distance d=1+x from the corner is >= d0=4r/(1-r)^2 (capped at 1/2); also (b) A<M+(1+x)X, (c) A<|x|X."""
import numpy as np
from hexinv import Hx,AL,s_
from ineq import ser
for tau in (.2,.3,.45,.5,.6,.8,1.):
    h=Hx(tau,0.); r=np.exp(-2*np.pi/3/tau); d0=min(.5,4*r/(1-r)**2); F=lambda x,u:sum(s_[k]*np.log(abs(h.Eh(AL[k],u)/h.Eh(AL[k]+1,u)))+x[k]*np.log(abs(h.E(AL[k],u))) for k in range(3)); Y,X,_=ser(tau,.5); X=-X; o=[]
    for x in np.linspace(-1+d0,-.5,12):
        xb=(1,x,-1-x); a=np.linspace(1/6-1e-3,.5-1e-7,200001); f=F(xb,a+0j); k=f.argmax(); A=f[k]; o.append((F(xb,a[k]+1j*np.linspace(0,tau/2,2001)[1:]).min()-A,Y+(1+x)*X-A,-x*X-A))
    o=np.array(o); print("tau %.2f d0 %.4f  min over positions of (a) %.1e (b) %.3f (c) %.3f"%(tau,d0,*o.min(0)))
