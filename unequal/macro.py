import sys,math,numpy as np
ARG=sys.argv[1:]; tau,t=float(ARG[0]),float(ARG[1]); eps=float(ARG[2]); NN=[int(v) for v in ARG[3:]]
sys.path.insert(0,'../hexproof'); sys.argv=['x',str(tau)]
from hexdd import *
from pinch import F
AL3=np.array([1/6,1/2,5/6])
def logE(x): return 0
def level(u,x):   # log|R| + x.l at height tau/2, u real mod 2
    from pinch import logEh
    f=F(u+1j*tau/2,(1.,1.,1.),tau); g=sum(x[k]*.5*(logEh(u-AL3[k]+1j*tau/2,tau)+logEh(u-AL3[k]+1+1j*tau/2,tau)) for k in range(3)); return f,g
def lamc():
    n=4000; u=np.arange(n)*2/n; f=F(u+1j*tau/2,(1.,1.,1.),tau)
    X=[(a,b,-a-b) for a in np.linspace(-eps,eps,9) for b in np.linspace(-eps,eps,9) if abs(a+b)<=eps+1e-9]; best=9e9
    for x in X:
        g=f+EL(u,x); d=(np.roll(g,-1)-np.roll(g,1))/(4/n); nz=np.sum(np.sign(d)!=np.sign(np.roll(d,1)))
        if nz<6: return 0.
        ex=d[(d-np.roll(d,1))*(np.roll(d,-1)-d)<=0]; pos=ex[(ex>0)]; neg=ex[(ex<0)]; best=min(best,np.sort(pos)[-3] if len(pos)>=3 else 0,np.sort(-neg)[-3] if len(neg)>=3 else 0)
    return 2*best
def EL(u,x):
    # l_k(u)=log|E(al_k,u)|, E ~ theta_1(u) of period lattice Z+i tau Z
    q=math.exp(-math.pi*tau); s=0
    for k in range(3):
        z=u-AL3[k]+1j*tau/2; th=sum(2*(-1)**m*q**((m+.5)**2)*np.sin((2*m+1)*np.pi*z) for m in range(12)); s=s+x[k]*np.log(abs(th))
    return s
def run(N,lams):
    X=Hex(Hx(tau,t),(N,)*3); n=len(X.W); K=np.zeros((n,n)); K[X.r,X.c]=X.v; m=int(round(eps*N)); co={}; nw=0
    fc=[(a,b,-a-b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]
    for f in fc:
        nw+=1
        for j in range(3*N):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: k=(X.iw[w],X.ib[b]); co[k]=co.get(k,0)+1
    C=np.zeros((n,n)); 
    for (a,b),v in co.items(): C[a,b]=v/nw
    sc=np.abs(K).max(1); K/=sc[:,None]; sb=np.abs(K).max(0); K/=sb; l0=np.linalg.slogdet(K); Ki=np.linalg.inv(K); mean=np.sum(C*K*Ki.T); out=[]
    for lam in lams:
        l=lam*N; s=np.linalg.slogdet(K*np.exp(l*C)); out.append((s[1]-l0[1]-l*N/2,s[0]*l0[0]))
    return mean-N/2,out
def LG(N,l,tt):
    d=np.arange(-3*N,3*N+1)-N/2; e=l*d-2*math.pi/tau*(d+tt)**2; e0=-2*math.pi/tau*(d+tt)**2; f=lambda v:v.max()+math.log(np.exp(v-v.max()).sum()); return f(e)-f(e0)
if __name__=='__main__':
    lc=lamc(); print("RES tau",tau,"t",t,"eps %.3f"%eps,"lam_c %.4f"%lc,"critical d/N %.4f"%(tau*lc/4/math.pi),flush=True); fr=(-.8,-.4,.4,.8,1.5,3.)
    for N in NN:
        mean,o=run(N,[f*lc for f in fr]); print("RES N",N,"E hbar-N/2 %.6f"%mean,"| lam/lam_c: remainder [remainder with t+.05]:"," ".join("%.1f: %.4f [%.3f]"%(f,g-LG(N,f*lc*N,t),g-LG(N,f*lc*N,t+.05)) for f,(g,s) in zip(fr,o)),"| sign ok",all(s>0 for _,s in o),flush=True)
