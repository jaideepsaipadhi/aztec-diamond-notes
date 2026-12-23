import sys,math
ARG=sys.argv[1:]; tau=float(ARG[0]); sys.argv=['x',str(tau)]
from twogas_joint3 import *; import twogas_joint3 as J; J.tau=tau
def cut1(X):
    E=[]
    for j in range(400):
        w=(j,-j-1,0); b=(j+1,-j,0)
        if w in X.iw and b in X.ib: E.append((w,b))
    n=len(E); g=X.solve([w for w,_ in E],[(b,c) for _,b in E for c in range(n)]).reshape(n,n); return np.array([X.K(w,b) for w,b in E])[:,None]*g
from pinch import crit
L=[(52,48,48),(56,52,48),(84,78,72)] if tau==.5 else [(52,48,48)]
for t in (.1,.2):
    C=gasC(t,40); XR=Hex(Hx(tau,t),(28,)*3); R0=np.trace(cut1(XR)).real-14
    for a in L:
        X=Hex(Hx(tau,t),a); T=cut1(X); l1=a[1]+a[2]-a[0]; EH=np.trace(T).real-l1/2; F2=2*crit(a,tau)[1]
        D=np.array([cf(T,[(0,1)]*len(T),(x,)) for x in xs])/C; G=np.real(np.fft.fft(D))/M; k0=int(np.argmax(G)); g=[G[(k0+k)%M] for k in (-1,0,1)]
        B=max(20*math.exp(-F2)/math.exp(-2*math.pi/tau*((1+t)**2-t*t)),1e-5)
        if min(g)<=0: print("RES tau",tau,"t",t,"a",a,"2F %.2f"%F2,"FAIL negative mass",g,"bound %.1e"%B,flush=True); continue
        lm=[math.log(v) for v in g]; f2=lm[2]+lm[0]-2*lm[1]; f1=(lm[2]-lm[0])/2; d=k0-f1/f2-(l1/2-t); d=(d-round(d))*4*math.pi/tau; r2=f2/(-4*math.pi/tau)-1; dE=EH-R0
        print("RES tau",tau,"t",t,"a",a,"2F %.2f"%F2,"| F2'' rel. error %.1e"%r2,"| F1' error %.1e"%d,"| bound %.1e"%B,"| EH-l1/2 %.8f, minus regular %.1e (bound %.1e)"%(EH,dE,20*math.exp(-F2)+1e-7),"PASS" if max(abs(r2),abs(d))<B and abs(dE)<20*math.exp(-F2)+1e-7 else "FAIL",flush=True)
