"""Local kernel J(p;b,w) = (1/2 pi i) int from conj p to p of f_{b,w}=beta_b omega_w du, path crossing the outer oval at a point NOT separated from a zero of f:
at al_l with w_l>b_l (zero of f; H=-inf there); for b=w+e_i+e_j at al_l (third index).  Kenyon-Okounkov-Sheffield / Boutillier-Cimasoni-de Tiliere.
Checks: (1) K J(p;.,w)=const*delta_w for every p in the closed upper half (interior, inner oval);  (2) |J| <= C e^{H(p)}, H(p)=log|f(p)|;  (3) independence of the choice when there are two zeros;
(4) J on the inner oval is the closed vertical loop, the same for all p there; (5) d/dp J = f(p) (so moving a crossing point changes the sum by the residue arc)."""
import numpy as np
from blind import Hx,AL
I3=np.eye(3,dtype=int); GX,GW=np.polynomial.legendre.leggauss(80)
class JK:
    def __init__(s,tau,t): s.h=Hx(tau,t); s.tau=tau; s.t=t
    def f(s,b,w,u):
        h=s.h; r=h.th(-s.t+u-np.dot(b,AL))*h.th(s.t+u+np.dot(w,AL))
        for k in range(3): r=r*h.E(AL[k],u)**(int(w[k])-int(b[k]))
        return r
    def seg(s,b,w,a,c): m=(a+c)/2;d=(c-a)/2; return d*(GW*s.f(b,w,m+d*GX)).sum()
    def J(s,b,w,p,which=0):
        z=[l for l in range(3) if w[l]>b[l]] or [l for l in range(3) if w[l]==b[l]]; a=AL[z[min(which,len(z)-1)]]
        # path: conj p -> (a, Im conj p) -> a -> (a, Im p) -> p, horizontal parts in the interior at height Im p; shift Re so that |Re p-a|<=1/2
        P=complex(p); x=P.real; a=a+round(x-a); y=P.imag; q=min(y,.5*s.tau*.6); pts=[np.conj(P),x-1j*q,a-1j*q,a+0j,a+1j*q,x+1j*q,P]; o=0
        for u,v in zip(pts,pts[1:]):
            if abs(u-v)>1e-14: o+=sum(s.seg(b,w,u+(v-u)*k/6,u+(v-u)*(k+1)/6) for k in range(6))
        return o/(2j*np.pi)
    def K(s,w,b):
        d=np.array(b)-np.array(w); i,j=[k for k in range(3) if d[k]==1]; A,B=(i,j) if (i,j)!=(0,2) else (2,0); return s.h.E(AL[A],AL[B])/(s.h.th(s.t+(np.array(w)+I3[A])@AL)*s.h.th(s.t+(np.array(w)+I3[B])@AL))
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for tau in (.4,.65,1.):
        S=JK(tau,.1); w0=np.array([1,-2,0]); worst=0;dg=[];bd=0;ind=0;der=0
        Ps=[.13+.05j*tau,.41+.2j*tau,.77+.33j*tau,.9+.45j*tau,.3+.5j*tau,.62+.5j*tau]
        for p in Ps:
            for a in range(-6,7):
                for c in range(-6,7):
                    w=w0+np.array([a,c,-a-c]); T=[]
                    for i,j in ((0,1),(1,2),(2,0)): b=w+I3[i]+I3[j]; T.append(S.K(w,b)*S.J(b,w0,p))
                    v=sum(T)
                    if a==0 and c==0: dg.append(v)
                    else: worst=max(worst,abs(v)/max(map(abs,T)))
                    b=w+I3[0]+I3[1]; J0=S.J(b,w0,p); bd=max(bd,abs(J0)/abs(S.f(b,w0,p)))
                    if sum(w0[l]>b[l] for l in range(3))==2: ind=max(ind,abs(S.J(b,w0,p,1)/J0-1))
                    if p.imag<.49*tau: e=1e-5; der=max(der,abs((S.J(b,w0,p+e)-S.J(b,w0,p-e))/(2*e)-(S.f(b,w0,p)-S.f(b,w0,np.conj(p)))/(2j*np.pi))/abs(S.f(b,w0,p)))
        # inner oval: same loop
        ov=max(abs(S.J(w0+np.array([a+1,c+1,-a-c]),w0,.3+.5j*tau)/S.J(w0+np.array([a+1,c+1,-a-c]),w0,.62+.5j*tau)-1) for a in range(-4,5) for c in range(-4,5))
        print("RES tau",tau,"| off-diagonal rows: max |K J|/max term %.1e"%worst,"| diagonal value",np.round(dg,6)[:2],"spread %.1e"%np.ptp(np.abs(dg)),"| max |J|/|f(p)| %.2f"%bd,"| two zeros, rel. difference %.1e"%ind,"| derivative %.1e"%der,"| inner oval, two points %.1e"%ov,flush=True)
