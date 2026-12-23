"""PRE-REGISTERED (Theorem M). Heights at f_0=(0,0,0) and f_d=(d,-d,0) in the gas facet: h(f)=L+Y(f), L discrete Gaussian with parameter z_N, independent of the local field Y; Y(f_0),Y(f_d) nearly independent for large d.
Test: exact joint law of (h(f_0),h(f_d)) (from K^-1) against the model: L common, Y_0, Y_d independent, their laws deconvolved from the exact one-face laws. No free parameter.
Success: the TV distance falls with d (d=1,2,3) in all cases, by a factor >= 5 from d=1 to d=3; and the control model WITHOUT the common L (product of the marginals) is worse at d=3 by a factor >= 5 whenever Var L > .02.
Also: Cov(h(f_0),h(f_d)) - Var L falls with d."""
import numpy as np
from hexinv import Hx,region,Kmat
from twist import edges_cut
n=16; q=np.exp(2j*np.pi*np.arange(n)/n)
def gram(tau,t,N):
    h=Hx(tau,t); B,W=region(N); K=Kmat(h,N,B,W); e=edges_cut(W,B); R=np.zeros((len(W),len(e))); 
    for k,(i,_) in enumerate(e): R[i,k]=1
    V=np.linalg.solve(K,R)[[j for _,j in e]]; return V*np.array([K[i,j] for i,j in e])[None,:]
def cf(G,d):       # E q0^{X_0} q1^{X_d}
    m=np.arange(len(G)); F=np.zeros((n,n),complex)
    for a in range(n):
        for b in range(n): x=np.where(m<d,q[a],q[a]*q[b]); F[a,b]=np.linalg.det(np.eye(len(G))+(x-1)[:,None]*G)
    return F
def run(tau,t,N,ds=(1,2,3,4)):
    G=gram(tau,t,N); z=-t+N/2; z-=round(z); T=lambda x:sum(x**(-k)*np.exp(-2*np.pi/tau*(k+z)**2) for k in range(-7,8)); Tq=np.array([T(x) for x in q])/T(1.); k=np.arange(-7,8); g=np.exp(-2*np.pi/tau*(k+z)**2); g/=g.sum(); vL=(g*k*k).sum()-(g*k).sum()**2; o=[]
    for d in ds:
        F=cf(G,d); c0=F[:,0]/Tq; c1=F[0,:]/Tq; ix=(np.arange(n)[:,None]+np.arange(n)[None,:])%n; M=c0[:,None]*c1[None,:]*Tq[ix]; law=lambda A:np.fft.fft2(A).real/n**2; tv=lambda A:abs(law(F)-law(A)).sum()/2
        p=G.diagonal(); C=np.diag(p)-G*G.T; cov=C[:,d:].sum(); o.append((tv(M),tv(F[:,:1]*F[:1,:]),cov-vL))
    return vL,o
if __name__=='__main__':
    for tau,t in ((.45,.1),(.45,.3),(.6,.15),(.6,.3)):
        for N in (12,13):
            v,o=run(tau,t,N); print("tau",tau,"t",t,"N",N,"Var L %.4f"%v,"| TV model, d=1..4:",' '.join("%.1e"%x[0] for x in o),"| TV without common part:",' '.join("%.1e"%x[1] for x in o),"| Cov-Var L:",' '.join("%+.1e"%x[2] for x in o),flush=True)
