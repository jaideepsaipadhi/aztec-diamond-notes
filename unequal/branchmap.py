"""The map Psi: branch point c0 (upper half annulus) -> shape [a1:a2:a3].
omega = eta*g, eta = th1(u-f)/sqrt(th1(u-c0)th1(u-c0bar)) du, f=Re c0, g = C0 + sum r_k (L(u-al_k)-L(u-f)), L=th1'/th1.
Linear conditions on real (C0,r1,r2,r3): g(c0)=0 (two real), int over an inner oval of omega = 0.  a_k = +-r_k eta(al_k), signs alternating along the outer oval.
Checks: rank 3; all a_k>0 ; triangle inequalities (sides>0); log|R| of the shape has exactly 2 sign changes; Psi has constant orientation; image area = area of {2 sign changes}; limits at both ends."""
import numpy as np
from genus2 import G2,AL
rng=np.random.default_rng(0)
class BM(G2):
    def L(s,u):
        d=sum((-1)**k*2*(2*k+1)*np.pi*s.q**((k+.5)**2)*np.cos((2*k+1)*np.pi*u) for k in range(12)); return d/s.t1(u)
    def psi(s,c0,n=600):
        f=c0.real; x=(np.arange(n)+.5)/n; uo=x+1j*s.tau/2
        def eta(path): return s.t1(path-f)/s.sq(path,c0)
        # inner oval; eta is real there up to a constant phase
        e=eta(uo); w=e/e[np.argmax(abs(e))]; w=np.real(w)
        G=np.array([np.ones(n)]+[np.real(s.L(uo-a)-s.L(uo-f)) for a in AL]); gc=np.array([1.]+[s.L(c0-a)-s.L(c0-f) for a in AL])
        A=np.array([gc.real,gc.imag,G@w/n]); A/=np.linalg.norm(A,axis=1)[:,None]; sv=np.linalg.svd(A); v=sv[2][-1]
        # residues: eta on the real axis is real, sqrt positive there; order of alphas after f changes nothing: eta is antiperiodic, sign = sign of th1(al-f)
        res=np.array([v[k+1]*np.real(s.t1(a-f))/abs(s.t1(a-c0)) for k,a in enumerate(AL)])
        alt=res*np.array([1,-1,1]); return alt/alt.sum(),sv[1]
def signs(tau,a,n=1200):
    th=(np.arange(n)+.37)*2/n; S=sum(a[k]*s0*sum(np.cos(np.pi*m*(th-AL[k]))/(m*np.sinh(np.pi*m*tau/2)) for m in range(1,40,2)) for k,s0 in enumerate((1,-1,1))); return int((S*np.roll(S,1)<0).sum())
if __name__=='__main__':
    for tau in (.3,.5,1.):
        g=BM(tau); bad=[0,0,0,0]; rk=9
        for _ in range(1500):
            c=rng.random()+1j*tau/2*rng.uniform(.01,.99); a,sv=g.psi(c); rk=min(rk,sv[2]/sv[0]); bad[0]+=not(a>0).all(); bad[1]+=not(max(a)<.5); bad[2]+=signs(tau,a)!=2
        # orientation and image area in the plane (a1,a2), sum=1. sides>0: a_k<1/2: triangle of area 1/8
        nx,ny=240,60; X=np.arange(nx)/nx+.001; Yv=tau/2*(1-np.cos(np.linspace(.03,np.pi-.03,ny)))/2; Pm=np.array([[g.psi(x+1j*y,200)[0][:2] for x in X] for y in Yv]); dx=np.roll(Pm,-1,1)-Pm; dy=Pm[1:]-Pm[:-1]; ar=.5*(dx[:-1,:,0]*dy[:,:,1]-dx[:-1,:,1]*dy[:,:,0])+.5*(dx[1:,:,0]*np.roll(dy,-1,1)[:,:,1]-dx[1:,:,1]*np.roll(dy,-1,1)[:,:,0])
        m=20000; q=rng.dirichlet((1,1,1),m*5); q=q[q.max(1)<.5][:m]; two=np.mean([signs(tau,v,300)==2 for v in q[:4000]])
        c1=[g.psi(x+1j*.0005*tau)[0] for x in (.33,.66,.98)]
        print("RES tau",tau,"| min relative 3rd singular value %.1e"%rk,"| failures: a>0 %d, sides>0 %d, two sign changes %d of 1500"%tuple(bad[:3]),"| cells of each orientation %d/%d"%((ar>0).sum(),(ar<0).sum()),"| image area/triangle %.4f, fraction of shapes with 2 sign changes %.4f"%(abs(ar.sum())/.125,two),"| near outer oval: max a_k",[round(float(v.max()),4) for v in c1],flush=True)
    for tau,c in ((.5,.8333333+.1612j),(.4,.8098+.1358j)): a=BM(tau).psi(c)[0]; print("RES inverse check tau",tau,"c0",c,"-> a/a3",np.round(a/a[2],3),"(expected 1.5,1.5,1 and 1.6,1.4,1)")
