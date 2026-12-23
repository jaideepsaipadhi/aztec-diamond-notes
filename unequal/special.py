"""Shapes a=(b,b,a3), a3 > b (two smaller half-widths equal): two loops, gamma_1 (Re = 1/3-sg, path j -> j+1) and gamma_2 (Re = 4/3+sg, path j -> j-1).
W_{j1 j2} = coefficients of det(1+M diag(x1,x2)), M(u,u') = S(u,u'+1)G(u')dv'/2pi on both loops, divided by Th(z0+(j1+j2)/2)/Th(z0).
Law: P(K1=m,K2=m+j) ~ sum_{j1-j2=j} W_{j1 j2} exp(-s(m+j/2+z)^2) + independent noises at the faces -f, f = +-(k,k,-2k).
usage: tau k b a3 [k b a3 ...]"""
import sys
ARG=sys.argv[1:]; tau=float(ARG[0]); sys.argv=['x',str(tau)]
from pinch import P,Q; import pinch as PI, pinch3 as P3
from twogas_joint3 import *; import twogas_joint3 as J; J.tau=tau
s=2*np.pi/tau
def Wtab(a,sg=.08,n=121,z0=.13,J1=5):
    v=tau*(np.arange(n)+.5)/n; u=np.concatenate([1/3-sg+1j*v,4/3+sg+1j*v]); lg=sum(2*a[k]*(np.log(P3.eh(u-Q[k],tau))-np.log(P3.eh(u-P[k],tau))) for k in range(3)); G=np.exp(lg); i=np.argmin(abs(v-tau/2)); ph=np.concatenate([np.full(n,G[i]/abs(G[i])),np.full(n,G[n+i]/abs(G[n+i]))]) if n%2 else None
    if n%2: G=G/ph
    else: raise ValueError('n odd')
    d=u[:,None]-u[None,:]; M=P3.Th(z0+(1-d)/2,tau)/(P3.Th(z0,tau)*P3.eh(-(d-1),tau))*G[None,:]*tau/(2*np.pi*n)
    r=J1; x=np.exp(2j*np.pi*np.arange(r)/r); D=np.array([[np.linalg.det(np.eye(2*n)+M*np.concatenate([np.full(n,p),np.full(n,q)])[None,:]) for q in x] for p in x]); c=np.fft.fft2(D)/r**2
    return np.array([[c[i,j]*P3.Th(z0,tau)/P3.Th(z0+(i+j)/2,tau) for j in range(r)] for i in range(r)])
def dd(f): return (f[1]+2*f[2])/3
def cut2(X,fs):
    E=[];lab=[]
    for k,(f,sgn) in enumerate(fs):
        for j in (range(0,400) if sgn>0 else range(-1,-400,-1)):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: E.append((w,b)); lab.append((k,sgn))
    n=len(E); g=X.solve([w for w,_ in E],[(b,c) for _,b in E for c in range(n)]).reshape(n,n); T=np.array([X.K(w,b) for w,b in E])[:,None]*g
    for _ in range(200):     # similarity by a diagonal matrix (gauge): equal row and column maxima
        A=abs(T)-np.diag(abs(np.diag(T)))+1e-300; q=np.sqrt(A.max(0)/A.max(1)); T=T*q[:,None]/q[None,:]
    return T,lab
def tv(A,B): return min(abs(A-np.roll(B,(i,j),(0,1))).sum()/2 for i in range(M) for j in range(M))
def law(w,z,o):    # w: dict j -> weight
    G=np.zeros((M,M)); c=-round(z)
    for j,wj in w.items():
        for m in range(c-8,c+9): v=wj*np.exp(-s*(m+j/2+z)**2); G[(m+(j if o>0 else 0))%M,(m+(0 if o>0 else j))%M]+=v
    return G/G.sum()
if __name__=="__main__":
    q=list(map(int,ARG[1:]))
    for k,b,a3 in zip(q[::3],q[1::3],q[2::3]):
        a=(b,b,a3); W=Wtab(a); W2=Wtab(a,sg=.11,z0=.31); wj={}
        for i in range(4):
            for j in range(4): wj[i-j]=wj.get(i-j,0)+W[i,j].real
        f=(k,k,-2*k); f1=(-k,-k,2*k); out=[]
        for t in (.05,.3,.6):
            X=Hex(Hx(tau,t),a); TT,lab=cut2(X,[(f1,-1),(f,1)]); Pm=np.real(np.fft.fft2(np.array([[cf(TT,lab,(x,y)) for y in xs] for x in xs])))/M**2; C1=gasC((t+dd(f1))%1,36); C2=gasC((t+dd(f))%1,36); z=t-.5*sum((P[i]-Q[i])*a[i] for i in range(3)); r=[]
            for w,o in ((wj,1),(wj,-1),({0:1.},1)): R=np.real(np.fft.fft2(np.fft.ifft2(law(w,z,o))*M**2*np.outer(C1,C2)))/M**2; r.append(tv(Pm,R))
            out.append(r)
        out=np.array(out); print("RES tau",tau,"a",a,"faces +-",f,"| W10 %.2e W01 %.2e W11 %.2e W20 %.1e (contour/z0 change %.0e)"%(W[1,0].real,W[0,1].real,W[1,1].real,W[2,0].real,abs(W-W2)[:3,:3].max()),"| TV two loops o=+1:"," ".join("%.1e"%v for v in out[:,0]),"o=-1:"," ".join("%.1e"%v for v in out[:,1]),"| one-gas law:"," ".join("%.1e"%v for v in out[:,2]),flush=True)
