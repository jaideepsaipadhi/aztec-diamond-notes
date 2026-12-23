"""Registered blind test of blind2.md. usage: blind2.py A|B|C"""
import sys
from g2pred import full
ARG=sys.argv[1]; sys.argv=['x','.4']
from twogas_joint3 import *
import twogas_joint3 as J
SH={'A':(.4,(1,1.5,2.5),(8,12,16)),'B':(.5,(1,1,1.75),(16,24,32)),'C':(.4,(1,2,3),(8,12))}
tau,sd,Ns=SH[ARG]; J.tau=tau
a=np.array([(sd[1]+sd[2])/2,(sd[0]+sd[2])/2,(sd[0]+sd[1])/2]); r=full(tau,a); s,q,H=r['s'],r['q'],r['H']; xc=np.array(r['x'])
def dd(f): return (f[1]+2*f[2])/3
def cut2(X,fs):
    E=[];lab=[]
    for k,(f,sg) in enumerate(fs):
        for j in (range(0,400) if sg>0 else range(-1,-400,-1)):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: E.append((w,b)); lab.append((k,sg))
    n=len(E); g=X.solve([w for w,_ in E],[(b,c) for _,b in E for c in range(n)]).reshape(n,n)
    return np.array([X.K(w,b) for w,b in E])[:,None]*g,lab
def gauss(z,Q):
    c=-np.round(z); G=np.zeros((M,M))
    for i in range(-5,6):
        for j in range(-5,6):
            k=c+np.array([i,j]); v=k+z; G[int(k[0])%M,int(k[1])%M]+=np.exp(-.5*v@Q@v)
    return G/G.sum()
def tv(P,R): return min(abs(P-np.roll(R,(i,j),(0,1))).sum()/2 for i in range(M) for j in range(M))
for N in Ns:
    A=tuple(int(round(N*v)) for v in a); assert all(abs(A[k]-N*a[k])<1e-9 for k in range(3))
    f=np.round(N*xc).astype(int); f[2]=-f[0]-f[1]; f1=tuple(int(v) for v in -f); f2=tuple(int(v) for v in f); o=[]; acc=0
    for t in (.05,.2,.4,.7):
        X=Hex(Hx(tau,t),A); T,lab=cut2(X,[(f1,-1),(f2,1)])
        if t==.05: acc=abs(T-cut2(rev(X),[(f1,-1),(f2,1)])[0]).max()
        P=np.real(np.fft.fft2(np.array([[cf(T,lab,(x,y)) for y in xs] for x in xs])))/M**2
        C1=gasC((t+dd(f1))%1,36); C2=gasC((t+dd(f2))%1,36); e=[]
        for z,corr in (((N*H+t,-N*H+t),True),((N*H+t,-N*H+t),False),((t,t),True)):
            Q=np.array([[s+q,s-q],[s-q,s+q]])/2 if corr else np.eye(2)*(s+q)/2
            G=gauss(np.array(z),Q); R=np.real(np.fft.fft2(np.fft.ifft2(G)*M**2*np.outer(C1,C2)))/M**2; e.append(tv(P,R))
        o.append(e)
    o=np.array(o)
    print("RES",ARG,"tau",tau,"sides",tuple(int(N*v) for v in sd),"faces",f1,f2,"gap*N %.1f accuracy %.0e"%(r['gap']*N,acc),"| TV per t:"," ".join("%.4f"%v for v in o[:,0]),"| max %.4f | Q12=0: %.3f | H=0: %.3f"%tuple(o.max(0)),flush=True)
