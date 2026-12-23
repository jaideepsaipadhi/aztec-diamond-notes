"""Pairing identity on a line Gamma through the point s*T' of the critical segment (T' = -T end), any sides: whites p0+(m,-m-1,0), m=-d..d-1.
(1) VU: sum over Gamma of omega(u') K beta(u) R(u')/R(u) acts on L^2(gamma) as the identity: test tr(X Q0) = tr X, X = M(1+M)^{-1}.
(2) det(1+XQ) = D(e^mu)/D(1) with the gas factor removed exactly (as step4b.py)."""
from step4 import *
from onegas_weight import tab
t=.23
def Tpoint(a,tau,th):
    F,l,D=tab(a,tau,2400); l1,l2=l[0]-l[2],l[1]-l[2]; k=int(round((th%2)*1200))%2400; A=np.array([[D(l1)[k],D(l2)[k]],[D(D(l1))[k],D(D(l2))[k]]]); return np.linalg.solve(A,-np.array([D(F)[k],D(D(F))[k]]))
def wv(h,p0,d,u):
    dt=lambda m:float(np.dot(m,AL)); p0=np.array(p0); W=[p0+(m,-m-1,0) for m in range(-d,d)]; B=[p0+(m+1,-m,0) for m in range(-d,d)]; E=[h.E(AL[k],u) for k in range(3)]; pw=lambda m:np.exp(sum(float(m[k])*np.log(E[k]+0j) for k in range(3)))
    be=np.array([h.th(-h.t+u-dt(b))/pw(b) for b in B]); om=np.array([h.th(h.t+u+dt(w))*pw(w) for w in W]); K=np.array([h.E(AL[0],AL[1])/(h.th(h.t+dt(w+(1,0,0)))*h.th(h.t+dt(w+(0,1,0)))) for w in W]); return be,om,K
for tau,a in ((.4,(24,20,16)),(.4,(18,16,12)),(.3,(14,12,9)),(.3,(24,22,17)),(.4,(20,20,15))):
    h,u,Ru,M,du=setup(tau,a,0.,t); n=len(u); th=crit(a,tau)[0]; T=Tpoint(a,tau,th); X=np.linalg.solve(np.eye(n)+M,M); D=lambda x:np.linalg.det(np.eye(n)+x*M)
    for s in (-.8,-.4,0.,.4,.8):
        c=-s*T; p0=(int(round(c[0])),int(round(c[1]))); p0=(p0[0],p0[1],-p0[0]-p0[1]); r=[]
        for d in (6,12,18):
            be,om,K=wv(h,p0,d,u); g=np.exp(-np.log(abs(om[d]))); Q0=(om.T@np.diag(K)@be)*(Ru[:,None]/Ru[None,:])*du; r.append(abs(np.trace(X@Q0)/np.trace(X)-1))
        d=12; be,om,K=wv(h,p0,d,u); nq=600; uq=1/3+1j*tau*(np.arange(nq)+.5)/nq; bq,oq,_=wv(h,p0,d,uq); G=-((bq@oq.T)*tau/(2*np.pi*nq)).real; e=[]
        for mu in (.8,-.8): Bm=np.diag((np.exp(mu)-1)*K); psi=np.linalg.solve(np.eye(2*d)+G@Bm,be); Q=(om.T@Bm@psi)*(Ru[:,None]/Ru[None,:])*du; e.append(abs(np.linalg.det(np.eye(n)+X@Q)/(D(np.exp(mu))/D(1))-1))
        print("tau",tau,"a",a,"F(th) %.1f"%crit(a,tau)[1],"T %s"%np.round(T,1),"| line through s=%.1f, centre %s"%(s,p0),"| tr(XQ0)/tr X - 1 for d=6,12,18:"," ".join("%.1e"%v for v in r),"| det identity (d=12): %.1e"%max(e),flush=True)
