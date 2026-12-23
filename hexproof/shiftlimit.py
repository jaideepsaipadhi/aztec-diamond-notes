"""Shift regime, larger N. (i) leading-order misfit; (ii) refined: each level k of the discrete Gaussian has its own real saddle in (zeta,eta) (no free parameter). mx = max modulus of the scaled integrand on the zeta/eta loops (1 = saddle dominates)."""
import numpy as np
from scipy.optimize import minimize_scalar
from regimes import V
l=.8; md=lambda g:(g+l/2)%l-l/2
def T(v,z,l): return v.h.Th(z,l)
def refined(v,l):
    # term k: exp(-l k -(2pi/tau)(k+z+(y-x)/2)^2) e^{F_w(y)-F_b(x)}: solve the coupled saddle by Newton on numerical derivatives, include Hessian and prefactor
    tau=v.h.tau; d=lambda n:float(np.dot(n,(1/6,1/2,5/6))); tot=0; e=1e-4
    for k in range(-3,4):
        G=lambda x,y: v.lg(np.array([y+0j]),v.w).real[0]-v.c0-v.lg(np.array([x+0j]),v.b).real[0]-v.a0-(2*np.pi/tau)*(k+v.z+(y-x)/2)**2
        p=np.array([v.sb,v.sw])
        for _ in range(60):
            x,y=p; g=np.array([(G(x+e,y)-G(x-e,y)),(G(x,y+e)-G(x,y-e))])/2/e; Hxx=(G(x+e,y)-2*G(x,y)+G(x-e,y))/e**2; Hyy=(G(x,y+e)-2*G(x,y)+G(x,y-e))/e**2; Hxy=(G(x+e,y+e)-G(x+e,y-e)-G(x-e,y+e)+G(x-e,y-e))/4/e**2; H=np.array([[Hxx,Hxy],[Hxy,Hyy]]); st=np.linalg.solve(H,-g); p=p+np.clip(st,-.02,.02)
            if abs(st).max()<1e-9: break
        x,y=p; tot+=np.exp(-l*k+G(x,y))/np.sqrt(abs(np.linalg.det(H)))*(v.h.th(-v.h.t+x-d(v.b))*v.h.th(v.h.t+y+d(v.w))/v.h.Eh(x,y))
    return tot
if __name__=='__main__':
    for tau,t in ((.45,.4),(.3,.2)):
        for x,y in ((1/2,1/2),(1/4,1/2),(3/8,1/2)):
            o=[]
            for N in (32,64,128,256):
                v=V(tau,t,N,x,y,500); a=sum(v.P(-l)); b=sum(v.P(0.)); m=max(np.exp(-v.lg(v.sb+v.iv,v.b).real-v.a0).max(),np.exp(v.lg(v.sw+v.iv,v.w).real-v.c0).max()); g=np.log(abs(a.real/b.real)); z=v.z; e=z+(v.sw-v.sb)/2; loc=np.log(T(v,z,-l)/T(v,z,0.)); rr=refined(v,l)/refined(v,0.); o.append((m,md(g+0*loc-np.log(T(v,e,-l)/T(v,e,0.))+loc),md(g-np.log(rr)+loc),md(g)))
            print("tau",tau,"distances",x,y,"s_w-s_b %.3f"%(v.sw-v.sb),"N=32..256: leading",' '.join("%+.1e"%q[1] for q in o),"| refined",' '.join("%+.1e"%q[2] for q in o),"| no shift",' '.join("%+.1e"%q[3] for q in o),"| mx",' '.join("%.0e"%q[0] for q in o),flush=True)
