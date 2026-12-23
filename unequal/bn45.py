import sys,math
ARG=sys.argv[1:]; tau=float(ARG[0]); sys.argv=['x',str(tau)]
from twogas_joint3 import *; import twogas_joint3 as J; J.tau=tau
def cut1(X):
    E=[]
    for j in range(400):
        w=(j,-j-1,0); b=(j+1,-j,0)
        if w in X.iw and b in X.ib: E.append((w,b))
    n=len(E); g=X.solve([w for w,_ in E],[(b,c) for _,b in E for c in range(n)]).reshape(n,n); return np.array([X.K(w,b) for w,b in E])[:,None]*g
SH=[((1,1,1),(8,12,16,20,24,28)),((13/12,1,1),(12,24,36)),((14/13,1,12/13),(13,26,39))]
from pinch import crit
for t in (.1,.2):
    C=gasC(t,40)
    for s,NN in SH:
        for N in NN:
            a=tuple(int(round(v*N)) for v in s); X=Hex(Hx(tau,t),a); T=cut1(X); l2=a[0]-a[1]+a[2]; EH=np.trace(T).real
            D=np.array([cf(T,[(0,1)]*len(T),(x,)) for x in xs])/C; G=np.real(np.fft.fft(D))/M; k0=int(np.argmax(G)); ks=np.arange(-3,4); L=np.array([math.log(abs(G[(k0+k)%M])) if G[(k0+k)%M]>0 else np.nan for k in ks])
            # local parabola about the largest mass: L = A-(b/2)(k+z)^2
            f2=L[4]+L[2]-2*L[3]; f1=(L[4]-L[2])/2; zz=-f1/f2   # centre at k=-(f1/|f2|)
            r=[]
            for sg in (1,-1):
                d=k0-f1/f2-(l2/2-sg*t); r.append((d-round(d))*4*math.pi/tau if d==d else d)
            d3=[L[5]-3*L[4]+3*L[3]-L[2],L[4]-3*L[3]+3*L[2]-L[1]]
            print("RES tau",tau,"t",t,"a",a,"2F %.2f"%(2*crit(a,tau)[1]),"| F2''/(-4pi/tau)-1 %.2e"%(f2/(-4*math.pi/tau)-1),"| F1' error (two orientations) %.2e %.2e"%tuple(r),"| 3rd diff %.1e %.1e"%tuple(d3),"| EH-l2/2 %.8f"%(EH-l2/2),flush=True)
