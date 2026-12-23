"""Registered blind test of blind3.md: heights at NON-central gas points. usage: blind3.py A|B|C [points]   ('points' only prints the faces and local gaps)"""
import sys
ARG=sys.argv[1]; ONLY=len(sys.argv)>2; src=open('blind2.py').read(); head=src[:src.index('for N in Ns:')]; sys.argv=['x',ARG]; exec(head)
from levels2 import Lev
V=Lev(tau,a); Lo=V.l[:,-1,:]; Go=V.G[-1]
def gapx(x,sg):
    f=sg*Go+np.asarray(x)@Lo; M_=f[(f>np.roll(f,1))&(f>=np.roll(f,-1))]; m_=f[(f<np.roll(f,1))&(f<=np.roll(f,-1))]; return M_.min()-m_.max() if len(M_)==2 else -1
s2=1 if gapx(xc,1)>0 else -1; g0=gapx(xc,s2)
def move(x,sg,d,frac):
    d=np.array(d,float); r=0
    while gapx(x+r*d,sg)>frac*g0: r+=.002
    return x+r*d
X2=move(xc,s2,(1,0,-1),.6); X1=move(-xc,-s2,(-1,1,0),.6)      # f2 moved along (1,0,-1), f1 along (-1,1,0): two different directions, 60% of the gap left
Ns={'A':(12,16),'B':(24,32),'C':(8,12)}[ARG]
for N in Ns:
    A=tuple(int(round(N*v)) for v in a); F=[]
    for x in (X1,X2): f=np.round(N*x).astype(int); f[2]=-f[0]-f[1]; F.append(tuple(int(v) for v in f))
    f1,f2=F; gg=(gapx(np.array(f1)/N,-s2)/g0,gapx(np.array(f2)/N,s2)/g0); cen=np.round(N*xc,1)
    if ONLY: print("RES",ARG,"N",N,"centre +-",cen,"faces",f1,f2,"local gap / central gap %.2f %.2f"%gg,"smallest N*gap %.2f"%(N*g0*min(gg))); continue
    o=[]; acc=0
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
    print("RES",ARG,"tau",tau,"sides",tuple(int(N*v) for v in sd),"faces",f1,f2,"local gap ratio %.2f %.2f accuracy %.0e"%(*gg,acc),"| TV per t:"," ".join("%.4f"%v for v in o[:,0]),"| max %.4f | Q12=0: %.3f | H=0: %.3f"%tuple(o.max(0)),flush=True)
