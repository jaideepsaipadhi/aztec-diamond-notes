"""Theorem FF outside the cone of Theorem Y: three different sides, Phi_3 < 0 < F(th). Law of the height at the central face against gas noise * discrete Gaussian z = t-l2/2 (centred), TV over t = .05,.3,.6.
Prediction for the size of the error: W_1 (pinch3.py), the weight of one path through the narrowest place. usage: tau a1,a2,a3 ... ['table']"""
import sys,math
ARG=sys.argv[1:]; tau=float(ARG[0]); TAB=ARG[-1]=='table'; SH=[tuple(int(v) for v in s.split(',')) for s in (ARG[1:-1] if TAB else ARG[1:])]
from pinch import crit,P,Q; import pinch3 as P3
sys.argv=['x',str(tau)]
from twogas_joint3 import *; import twogas_joint3 as J; J.tau=tau
def Dv(x): return 2*sum(math.cos(math.pi*n*x)/(n*math.sinh(math.pi*n*tau/2)) for n in range(1,60,2))
def cut1(X,f):
    E=[]
    for j in range(0,400):
        w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
        if w in X.iw and b in X.ib: E.append((w,b))
    n=len(E); g=X.solve([w for w,_ in E],[(b,c) for _,b in E for c in range(n)]).reshape(n,n); return np.array([X.K(w,b) for w,b in E])[:,None]*g,[(0,1)]*n
for a in SH:
    th,F_,d2,nm,mx=crit(a,tau); ph=[a[m]*Dv(0)-(sum(a)-a[m])*abs(Dv(2/3)) for m in range(3)]; w=P3.W(a,tau).real
    if TAB: print("RES tau",tau,"a",a,"sides",(a[1]+a[2]-a[0],a[0]+a[2]-a[1],a[0]+a[1]-a[2]),"maxima",np.round(mx,2),"Phi",np.round(ph,2),"W_1 %.1e"%w[1]); continue
    out=[]
    for t in (.05,.3,.6):
        X=Hex(Hx(tau,t),a); TT,lab=cut1(X,(0,0,0)); Pm=np.real(np.fft.fft(np.array([cf(TT,lab,(x,0.)) for x in xs])))/M; C=gasC(t%1,36); z=t-.5*sum((P[k]-Q[k])*a[k] for k in range(3)); G=np.zeros(M); c=-round(z)
        for m in range(c-8,c+9): G[m%M]+=np.exp(-2*np.pi/tau*(m+z)**2)
        G/=G.sum(); G2=np.roll(G[::-1],1); r=[]
        for g in (G,G2): R=np.real(np.fft.fft(np.fft.ifft(g)*M*C))/M; r.append(min(abs(Pm-np.roll(R,i)).sum()/2 for i in range(M)))
        Tz=lambda v:sum(math.exp(-2*math.pi/tau*(k+v)**2) for k in range(-8,9)); zr=z-round(z); r.append(w[1]*Tz(zr+.5)/Tz(zr)); out.append(r)
    out=np.array(out); print("RES tau",tau,"a",a,"F(th) %.2f Phi_3 %.2f"%(F_,min(ph)),"W_1 %.1e"%w[1],"| TV, two orientations:",[" ".join("%.1e"%v for v in out[:,k]) for k in (0,1)],"| p_1(t):"," ".join("%.1e"%v for v in out[:,2]),"| TV/p_1:"," ".join("%.2f"%v for v in out[:,0]/out[:,2]),flush=True)
