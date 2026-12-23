"""Lemma 9 with frozen signs (g -> -g, Q -> +Q, D_L(e^{mu})), d = .6 N. Predicted exponent (saddle estimate, one shift rho for u' and one for u):
end term ~ exp(-(d lam)^2/|F''|), lam = |(l_1-l_2)'(th)|, F'' = second derivative of F along the oval."""
from step4 import *
t=.23
for tau,shapes in ((.3,((10,10,7),(14,14,10),(20,20,14),(24,24,17))),(.4,((8,8,6),(12,12,9),(16,16,12),(20,20,15),(28,28,21)))):
    for a in shapes:
        d=round(.6*a[0]); h,u,Ru,M,du=setup(tau,a,.7,t); n=len(u); X=np.linalg.solve(np.eye(n)+M,M); D=lambda x:np.linalg.det(np.eye(n)+x*M); be,om,K=waves(h,d,u); nq=600; uq=1/3+1j*tau*(np.arange(nq)+.5)/nq; bq,oq,_=waves(h,d,uq); g=-((bq@oq.T)*tau/(2*np.pi*nq)).real; e=[]
        for mu in (1.,.5,-.5,-1.): Bm=np.diag((np.exp(mu)-1)*K); psi=np.linalg.solve(np.eye(2*d)+g@Bm,be); Q=(om.T@Bm@psi)*(Ru[:,None]/Ru[None,:])*du; e.append(abs(np.linalg.det(np.eye(n)+X@Q)/(D(np.exp(mu))/D(1))-1))
        th,F,F2,*_=crit(a,tau); l=lambda k,x:np.log(abs(h.E(AL[k],x+1j*tau/2))); lam=abs((l(0,th+1e-4)-l(1,th+1e-4)-l(0,th-1e-4)+l(1,th-1e-4))/2e-4)
        print("RES tau",tau,"a",a,"d",d,"F(th) %.1f"%F,"| max error over mu %.1e"%max(e),"| exp(-(d lam)^2/|F''|) = %.1e"%np.exp(-(d*lam)**2/abs(F2)),flush=True)
