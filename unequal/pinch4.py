"""Unexpanded formula (pinch3.md): columns W (contour integral), T2 (pinch2.md), one gas, two gas. usage: pinch4.py tau l1 l2 l3a l3b ... ['table']: sides (l1,l2,l3)"""
import sys
ARG=sys.argv[1:]; tau=float(ARG[0]); n_=int(ARG[1]); l2_=int(ARG[2]); TAB=ARG[-1]=='table'; MS=[int(v) for v in (ARG[3:-1] if TAB else ARG[3:])]
from pinch import *; import pinch as PI
import pinch3 as P3
Tp=PI.T2; Fp=PI.F
sys.argv=['x',str(tau)]
from g2pred import full
from twogas_joint3 import *; import twogas_joint3 as J; J.tau=tau
AL_=np.array([1/6,1/2,5/6]); s=2*np.pi/tau
def dd(f): return (f[1]+2*f[2])/3
def lobes(a,n=1200):     # face f maximising (lower max - higher min) of F+f.l, away from 0
    u=np.arange(n)*2/n+1j*tau/2; F0=Fp(u,a,tau); q=np.exp(-np.pi*tau); k=np.arange(10); c=(-1.)**k*2*q**((k+.5)**2); m=(2*k+1)*np.pi; l=np.array([np.log(abs((c*np.sin(m*(u-b)[:,None])).sum(1))) for b in AL_]); best=[]
    for x in range(-int(a[0]),int(a[0])+1):
        for y in range(-int(a[1]),int(a[1])+1):
            zf=-x-y
            if abs(zf)>=a[2] or x<=0: continue
            f=F0+np.array([x,y,zf])@l; M_=np.sort(f[(f>np.roll(f,1))&(f>=np.roll(f,-1))]); m_=np.sort(f[(f<np.roll(f,1))&(f<=np.roll(f,-1))])
            # one-gas picture on the double cover: contours round p's / q's separated: 3 max, 3 min (or 2,2 outside)
            if len(M_)==3 and len(m_)==3: best.append((M_[0]-m_[-1],(x,y,zf)))
    best.sort(key=lambda r:-r[0]); return best[0]
def cut2(X,fs):
    E=[];lab=[]
    for k,(f,sg) in enumerate(fs):
        for j in (range(0,400) if sg>0 else range(-1,-400,-1)):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: E.append((w,b)); lab.append((k,sg))
    n=len(E); g=X.solve([w for w,_ in E],[(b,c) for _,b in E for c in range(n)]).reshape(n,n); return np.array([X.K(w,b) for w,b in E])[:,None]*g,lab
def tv(P,R): return min(abs(P-np.roll(R,(i,j),(0,1))).sum()/2 for i in range(M) for j in range(M))
def lawK(w,z,o):       # P(K1=m+o*j... ) weights w_j, exp(-s(m+j/2+z)^2)
    G=np.zeros((M,M)); c=-round(z)
    for j,wj in enumerate(w):
        for m in range(c-8,c+9):
            v=wj*np.exp(-s*(m+j/2+z)**2); G[(m+(j if o>0 else 0))%M,(m+(0 if o>0 else j))%M]+=v
    return G/G.sum()
for m in MS:
    j0=None
    a=((l2_+m)/2,(n_+m)/2,(n_+l2_)/2); w2,th,F_,d2,e1=Tp(a,tau); w=np.maximum(P3.W(a,tau).real,0); r_=full(tau,a); g=r_['gap']; f=np.round(r_['x']).astype(int); f[2]=-f[0]-f[1]; f=tuple(int(v) for v in f); f1=tuple(-v for v in f); p0=w/w.sum(); zc=.5*sum((PI.P[k]-PI.Q[k])*a[k] for k in range(3))
    if TAB: print("RES tau",tau,"sides",(n_,l2_,m),"F(th) %.3f F'' %.1f"%(F_,d2),"weights (without theta factor) j=0..4",np.round(p0[:5],4),"faces",f1,f,"gap there %.2f"%g); continue
    out=[];acc=0
    for t in (.05,.2,.4,.7):
        assert all(v==int(v) for v in a); X=Hex(Hx(tau,t),tuple(int(v) for v in a)); TT,lab=cut2(X,[(f1,-1),(f,1)])
        if t==.05: acc=abs(TT-cut2(rev(X),[(f1,-1),(f,1)])[0]).max()
        Pm=np.real(np.fft.fft2(np.array([[cf(TT,lab,(x,y)) for y in xs] for x in xs])))/M**2; C1=gasC((t+dd(f1))%1,36); C2=gasC((t+dd(f))%1,36); e=[]
        for ww,o in ((w,-1),(w2,-1),(w[:1],1)):
            R=np.real(np.fft.fft2(np.fft.ifft2(lawK(ww,t-zc,o))*M**2*np.outer(C1,C2)))/M**2; e.append(tv(Pm,R))
        q=r_['q']; Q=np.array([[s+q,s-q],[s-q,s+q]])/2; zz=np.array([r_['H']+t,-r_['H']+t]); G=np.zeros((M,M)); c=-np.round(zz)
        for i in range(-6,7):
            for j in range(-6,7): v=c+np.array([i,j])+zz; G[int(c[0]+i)%M,int(c[1]+j)%M]+=np.exp(-.5*v@Q@v)
        G/=G.sum(); R=np.real(np.fft.fft2(np.fft.ifft2(G)*M**2*np.outer(C1,C2)))/M**2; e.append(tv(Pm,R)); out.append(e)
    out=np.array(out); print("RES tau",tau,"sides",(n_,l2_,m),"faces",f1,f,"acc %.0e"%acc,"| weights",np.round(p0[:4],3),"| TV unexpanded:"," ".join("%.1e"%v for v in out[:,0]),"| expanded:"," ".join("%.1e"%v for v in out[:,1]),"| one gas (j=0):"," ".join("%.1e"%v for v in out[:,2]),"| two gas:"," ".join("%.1e"%v for v in out[:,3]),flush=True)
