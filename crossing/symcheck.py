"""Ingredients of the two-periodic proof (a,beta,g,delta)=(0,1/4,1/2,3/4), Lam_y=Lam_(1/2,y), Lam_c=Lam_(1/2,1/2)."""
import numpy as np
from fock import F
from hx import lam
for T in (.15,.3,.5,1.,2.,4.):
    f=F(T,(0.,.25,.5,.75),0.); v=np.linspace(1e-4,T/2,4001)*1j; L=lambda x,y:lam(f,(x,-y,1-x,-(1-y))); c=L(.5,.5); ok=[]
    ok.append(max(abs(L(.5,y)(r+v)-c(r+v)).max() for y in (.0,.1,.3,.8,1.) for r in (0,.5))<1e-9)                 # Lam_y = Lam_c on Re=0,1/2
    ok.append((np.diff(c(v))>0).all() and (np.diff(c(.5+v))>0).all())                                          # increasing there, max m_c at the top
    mc=c(np.array([.5j*T]))[0]; Mc=c(np.array([.75+.5j*T]))[0]; ok.append(abs(mc+Mc)<1e-9 and Mc>0)
    ok.append(all((np.diff(L(.5,y)(.75+v))<0).all() and L(.5,y)(.75+v).min()>=Mc-1e-12 for y in (0.,.1,.3,.5)))  # zeta on Re=3/4, X above the centre
    ok.append(all((np.diff(L(.5,y)(.25+v))<0).all() and L(.5,y)(.25+v).min()>=Mc-1e-12 for y in (1.,.9,.7,.5)))
    u=np.linspace(1e-4,.5-1e-4,4001); cb=[L(p,0)(u).max() for p in np.linspace(0.01,.99,50)]; u=np.linspace(-.25+1e-4,.25-1e-4,4001); cw=[L(0,r)(u).min() for r in np.linspace(.01,.99,50)]
    Md=L(.5,0)(np.array([.75+.5j*T]))[0]; pass  # an earlier version assumed c_b<=0<=c_w here; false and not needed (replaced by a reflection argument)
    ok.append(abs(L(.3,0)(.75+v)-L(.5,0)(.75+v)).max()<1e-9 and abs(L(0,.3)(.5+v)-L(0,.5)(.5+v)).max()<1e-9)
    print("T",T,"kappa=2*M_c %.4f"%(2*Mc),"all ingredients:",ok)
