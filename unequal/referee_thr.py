"""Hostile read, tests. (A) norm and off-diagonal decay of (1+gB)^{-1} on T against d.  (B) critical part of the trace on the outward cut from (d,-d,0) (lam = 1) and from (-d,d,0): tr(X Q0), Q0 = sum omega K beta over the cut to the boundary."""
from step4 import *
t=.23
for tau in (.3,.4,.6,.9):
    h=Hx(tau,t); r=[]
    for d in (4,8,16,32):
        nq=800; uq=1/3+1j*tau*(np.arange(nq)+.5)/nq; bq,oq,K=waves(h,d,uq); g=-((bq@oq.T)*tau/(2*np.pi*nq)).real
        for mu in (1.5,-1.5): A=np.linalg.inv(np.eye(2*d)+g@np.diag((np.exp(mu)-1)*K)); r.append((d,mu,np.linalg.norm(A,2),abs(A[0,min(2*d-1,8)]),abs(A[d,-1]),abs(A[-1,d]),np.linalg.det(np.eye(2*d)+g@np.diag((np.exp(mu)-1)*K))*np.exp(0)))
    print("tau",tau,"| d, mu, ||(1+gB)^-1||, entries far from the diagonal, det:"); [print("    %3d %+.1f  norm %.3f  (0,8) %.0e (d,end) %.0e (end,d) %.0e  det %.6g"%x) for x in r]
print("(B)")
for tau,a,L in ((.3,(14,14,10),.7),(.4,(16,16,12),.7),(.4,(28,28,21),0.)):
    h,u,Ru,M,du=setup(tau,a,L,t); n=len(u); X=np.linalg.solve(np.eye(n)+M,M); dt=lambda m:float(np.dot(m,AL)); E=[h.E(AL[k],u) for k in range(3)]; pw=lambda m:np.prod([E[k]**float(m[k]) for k in range(3)],axis=0)
    def term(m):
        w=(m,-m-1,0); b=(m+1,-m,0); be=h.th(-h.t+u-dt(b))/pw(b); om=h.th(h.t+u+dt(w))*pw(w); k=h.E(AL[0],AL[1])/(h.th(h.t+dt((m+1,-m-1,0)))*h.th(h.t+dt((m,-m,0)))); return (X*((om*Ru)[:,None]*(be/Ru)[None,:]*k*du).T).sum().real
    tr=np.trace(X).real
    for d in (0,2,round(.4*a[0]),round(.6*a[0]),round(.8*a[0])): p=sum(term(m) for m in range(d,a[0])); q=sum(term(m) for m in range(-a[0],-d)); print("tau",tau,"a",a,"L",L,"d",d,"| tr X = %.4f | outward from (d,-d,0): %.1e, from (-d,d,0): %.1e | between: %.6f"%(tr,p,q,sum(term(m) for m in range(-d,d))))
