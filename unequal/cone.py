"""kappa=D(0)/|D(2/3)| at the inner oval. Cone kappa*a_m>=a_j+a_k is spanned by (1,1,kappa-1) and permutations. Phi_i(v)=a_i D0(v)-(a_j+a_k)d1(v) on V_{q_i}.
Needed: f(v)=[Phi_i(v)-Phi_i(1/2)]-(a_k/2)W(v)>=0, W=|X_(v)|-X, for the three spanning rays and all i!=k. Prints min f/(1/2-v)^2 over v."""
import numpy as np,sys
sys.argv=['x']
from blind import *
v=np.linspace(.0004,.4999,1500); lg=lambda h,x,u:np.log(abs(h.Eh(x,u)))
for tau in (.12,.15,.2,.3,.45,.6,.8,1.,1.3,1.6):
    h=Hx(tau,0.); y=1j*tau*np.append(v,.5); D0=lg(h,1.,y)-lg(h,0.,y); d1=-(lg(h,1+2/3,y)-lg(h,2/3,y)); X_=np.log(abs(h.E(0,y)))-np.log(abs(h.E(0,1/3+y))); W=(-X_)-(-X_[-1]); ka=D0[-1]/d1[-1]; o=[]
    for a in ((1,1,ka-1),(1,ka-1,1),(ka-1,1,1)):
        Phi=a[0]*D0-(a[1]+a[2])*d1; f=Phi-Phi[-1]-a[2]/2*W; o.append((f[:-1]/(.5-v)**2).min())
    print("RES tau",tau,"kappa %.5f (2<kappa<3)"%ka,"X %.4f"%-X_[-1]," min of the three functions/(1/2-v)^2:"," ".join("%.4f"%t for t in o))
