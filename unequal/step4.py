"""Step 4 of THRESHOLD.md. Segment T: whites (m,-m-1,0), blacks (m+1,-m,0), m = -d..d-1 (faces f1 = (-d,d,0), f2 = (d,-d,0)).
g = sg int_{Re u = 1/3} beta_b omega_w du/(2 pi i) (gas inverse), B = (e^mu-1) K on the T edges.
psi_u = (1+gB)^{-1} beta(u); Q(u',u) = Omega(u') B psi_u; test det(1 + s X Q)/... = D_L(e^{+-mu})/D_L(1), X = (1+M_L)^{-1} M_L with the factor R(u')/R(u)."""
import sys; sys.path.insert(0,'../hexproof')
import numpy as np
from hexinv import Hx,AL,s_
from pinch import crit
def setup(tau,a,L,t,n=200):
    h=Hx(tau,t); z=-t+.5*(a[0]-a[1]+a[2]); z-=round(z); th=crit(a,tau)[0]; v=tau*(np.arange(n)+.5)/n; u=th+1j*v; R=lambda q:np.prod([(h.Eh(AL[k],q)/h.Eh(AL[k]+1,q))**float(s_[k]*a[k]) for k in range(3)],axis=0); G=R(u+1)/R(u); d=u[None,:]-u[:,None]; M=h.Th(z+(1+d)/2,L)/h.Th(z,L)/h.Eh(0.,1+d)*G[None,:]*tau/(2*np.pi*n); return h,u,R(u),M,tau/(2*np.pi*n)
def waves(h,d,u):
    dt=lambda m:float(np.dot(m,AL)); W=[(m,-m-1,0) for m in range(-d,d)]; B=[(m+1,-m,0) for m in range(-d,d)]; E=[h.E(AL[k],u) for k in range(3)]; pw=lambda m:np.prod([E[k]**float(m[k]) for k in range(3)],axis=0)
    be=np.array([h.th(-h.t+u-dt(b))/pw(b) for b in B]); om=np.array([h.th(h.t+u+dt(w))*pw(w) for w in W]); K=np.array([h.E(AL[0],AL[1])/(h.th(h.t+dt(np.add(w,(1,0,0))))*h.th(h.t+dt(np.add(w,(0,1,0))))) for w in W]); return be,om,K
if __name__=="__main__":
    t=.23
    for tau,a,L in ((.3,(14,14,10),0.),(.3,(14,14,10),.7),(.4,(12,12,9),.7),(.3,(20,20,14),-.4)):
        h,u,Ru,M,du=setup(tau,a,L,t); n=len(u); X=np.linalg.solve(np.eye(n)+M,M); D=lambda x:np.linalg.det(np.eye(n)+x*M)
        for d in (3,6,9,12):
            be,om,K=waves(h,d,u); nq=400; uq=1/3+1j*tau*(np.arange(nq)+.5)/nq; bq,oq,_=waves(h,d,uq); g=(bq@oq.T)*tau/(2*np.pi*nq); g=g.real; dg=np.diag(g)*K; out=[]
            for mu in (.8,-.5):
                res=[]
                for sg in (1,-1):
                    Bm=np.diag((np.exp(mu)-1)*K); psi=np.linalg.solve(np.eye(2*d)+sg*g@Bm,be); Q=(om.T@Bm@psi)*(Ru[:,None]/Ru[None,:])*du
                    # X carries du' of the second variable already; Q the du of the pairing
                    for s in (1,-1):
                        val=np.linalg.det(np.eye(n)+s*X@Q/du*1.0*du)
                        for e in (1,-1): res.append((abs(val/(D(np.exp(e*mu))/D(1))-1),sg,s,e))
                out.append(min(res))
            print("tau",tau,"a",a,"L",L,"d",d,"| edge probability in the gas %.3f..%.3f"%(dg.min(),dg.max()),"| ratio-1, (sign g, sign Q, orientation):"," ".join("%.1e %s"%(r[0],r[1:]) for r in out),flush=True)
