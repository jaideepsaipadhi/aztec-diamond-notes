"""(1) variation identity  d_L S_L(x,y) = (1/2 pi i) oint S_L(x,ze) S_L(ze,y) dze + c S_L(x,y) + c0 , ze on a vertical loop in each of the cells cut out by Re x, Re y (mod 2)
(2) d_L log(Th_L(z) D_L) from the regular part of S*_L on a loop, against the derivative of sum_j lam^j W_j Th_L(z+j/2)."""
import numpy as np, sys
sys.path.insert(0,'../hexproof')
from hexinv import Hx,AL,s_
from pinch import crit
tau=.4; h=Hx(tau,.2); z=.37
S=lambda x,y,L,e=0:h.Th(z+(y-x)/2,L)/h.Th(z,L)/h.Eh(x,y)
n=400; v=1j*tau*(np.arange(n)+.5)/n
for x,y,L in ((.3+.05j,1.1+.11j,.7),(1.4+.02j,.2+.09j,.7),(.3+.05j,.9+.11j,-.5+.3j)):
    dS=(S(x,y,L+1e-5)-S(x,y,L-1e-5))/2e-5; r=[]
    for ze in ((x.real+y.real)/2,(x.real+y.real)/2+1): u=ze+v; I=(S(x,u,L)*S(u,y,L)).sum()*tau/(2*np.pi*n); r.append((dS-I)/S(x,y,L)); r.append((dS+I)/S(x,y,L))
    print("x",x,"y",y,"L",L,"| (dS -+ I)/S, loop between / outside:"," ".join("%.6f%+.6fi"%(q.real,q.imag) for q in r))
# (2)
for a,lamf in (((12,12,9),0),((12,12,9),1),((12,10,8),0),((12,10,8),1)):
    zz=-.2+.5*(a[0]-a[1]+a[2]); zz-=round(zz); th=crit(a,tau)[0]; m=160; u=th+1j*tau*(np.arange(m)+.5)/m
    R=lambda q:np.prod([(h.Eh(AL[k],q)/h.Eh(AL[k]+1,q))**float(s_[k]*a[k]) for k in range(3)],axis=0); mu=R(u+1)/R(u)*tau/(2*np.pi*m)
    def SL(X,Y,L): return h.Th(zz+(Y[None,:]-X[:,None])/2,L)/h.Th(zz,L)/h.Eh(X[:,None],Y[None,:])
    logZ=lambda L:np.log(h.Th(zz,L)*np.linalg.det(np.eye(m)+SL(u,u+1,L)*mu[None,:]*np.exp(L*lamf)))
    L=.7; d=(logZ(L+1e-5)-logZ(L-1e-5))/2e-5; mm=mu*np.exp(L*lamf); X=np.linalg.inv(np.eye(m)+SL(u,u+1,L)*mm[None,:]); e=1e-5; dv=(h.Th(zz+e,L)-h.Th(zz-e,L))/(2*e)/h.Th(zz,L)
    for c in (th+.5,th+1.5):
        q=c+1j*tau*(np.arange(m)+.5)/m; reg=.5*dv-np.einsum('qa,ab,bq->q',SL(q,u+1,L)*mm[None,:],X,SL(u,q,L)); T=reg.sum()*tau/(2*np.pi*m); print("a",a,"lam = e^{%dL}"%lamf,"loop at th+%.1f"%(c-th),"| -T - z = %.8f"%(-T-zz).real,"d_L log(Th D) = %.8f"%d.real,"difference %.8f"%(-T-zz-d).real)
