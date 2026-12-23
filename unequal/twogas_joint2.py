import sys
from hexdd import *
M=20; xs=2*np.pi*np.arange(M)/M; tau=float(sys.argv[1]); TS=np.arange(8)/8
def cut(X,faces):
    E=[];lab=[]
    for s,m in enumerate(faces):
        for j in (range(m,5*max(X.A)) if m>=0 else range(m-1,-5*max(X.A),-1)):
            w=(j,-j-1,0); b=(j+1,-j,0)
            if w in X.iw and b in X.ib: E.append((w,b)); lab.append((s,1 if m>=0 else -1))
    n=len(E); g=X.solve([w for w,_ in E],[(b,q) for _,b in E for q in range(n)]).reshape(n,n); return np.array([X.K(w,b) for w,b in E])[:,None]*g,lab
def cf(T,lab,x): d=np.array([np.exp(1j*sg*x[s])-1 for s,sg in lab]); return np.linalg.det(np.eye(len(T))+d[:,None]*T)
C={}
def gasC(t,ref):
    h=Hx(tau,t); T,lab=cut(Hex(h,(ref,)*3),[0]); z=-t+ref/2; R=round(z); zr=z-R; return np.array([cf(T,lab,(x,))/(h.Th(zr,-1j*x)/h.Th(zr))*np.exp(-1j*x*R) for x in xs])   # Th_l(z)=e^{-lR}Th_l(zr), l=-ix
def data(N,m):
    out=[]
    for t in TS:
        X=Hex(Hx(tau,t),((3*N)//2,(3*N)//2,N)); T,lab=cut(X,[-m,m]); F=np.array([[cf(T,lab,(x,y)) for y in xs] for x in xs]); H=np.fft.fft2(F/np.outer(C[t],C[t]))/M**2; G=np.real(H); out.append(G); 
    return out
def fitall(Gs,thr,q12=True):
    best=None; P=[]
    k0=None
    for t,G in zip(TS,Gs):
        idx=[(a,b) for a in range(M) for b in range(M) if G[a,b]>thr]; P.append(idx)
    c=np.array(P[0][0]); w=lambda v:(np.array(v)-c+M//2)%M-M//2
    for u in (1,-1):
        for J in range(-3,4):          # labels may slide by an integer along (1,1) between t=0 and 1 only through u t itself
            pass
        R=[];y=[]
        for t,G,idx in zip(TS,Gs,P):
            ks=max(idx,key=lambda v:G[v]); a=w(ks)
            for v in idx:
                if v==ks: continue
                k=w(v); r=lambda k:np.array([-.5*k[0]**2-k[0]*u*t,-.5*k[1]**2-k[1]*u*t,-k[0]*k[1]-(k[0]+k[1])*u*t,-k[0],-k[1]],float); R.append(r(k)-r(a)); y.append(np.log(G[v]/G[ks]))
        R=np.array(R);y=np.array(y); 
        if not q12: R=R[:,[0,1,3,4]]
        s=np.linalg.lstsq(R,y,rcond=None)[0]; mis=abs(R@s-y).max()
        if best is None or mis<best[0]: best=(mis,u,s,len(y))
    return best
if __name__=='__main__':
    for t in TS: C[t]=gasC(t,60)
    print("RES tau",tau,"min |C| %.4f"%min(abs(c).min() for c in C.values()),"C check ref 60 vs 48: %.0e"%max(abs(gasC(t,48)*np.exp(1j*xs*0)/C[t]*np.exp(1j*xs*j)-1).max() if False else min(abs(gasC(t,48)/C[t]*np.exp(1j*xs*j)-1).max() for j in range(-20,21)) for t in TS[:3]),flush=True)
    for N in map(int,sys.argv[2:]):
        m=3*int(round(1.04*N/3)); Gs=data(N,m); neg=min(G.min() for G in Gs); mis,u,s,n=fitall(Gs,.01); m0=fitall(Gs,.01,False)[0]; Q=np.array([[s[0],s[2]],[s[2],s[1]]]); z0=np.linalg.solve(Q,s[3:]); mlow=fitall(Gs,1e-3)
        print("RES  N",N,"m",m,"data points",n,"max misfit %.4f"%mis,"(Q12=0: %.3f)"%m0,"| Q11 %.4f Q22 %.4f Q12 %.4f u %+d z0"%(Q[0,0],Q[1,1],Q[0,1],u),np.round(z0,4),"| min G %.0e"%neg,"| thr 1e-3: %d pts misfit %.3f"%(mlow[3],mlow[0]),flush=True)
