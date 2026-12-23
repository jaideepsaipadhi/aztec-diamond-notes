import sys
from hexdd import *
M=20; xs=2*np.pi*np.arange(M)/M; tau=float(sys.argv[1]); TS=np.array([0,1,2,3,5,6,7])/8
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
    h=Hx(tau,t); best=None
    for rf in (ref,ref+1):
        z=-t+rf/2; R=round(z); zr=z-R; th=np.array([h.Th(zr,-1j*x)/h.Th(zr)*np.exp(1j*x*R) for x in xs])
        if best is None or abs(th).min()>best[0]: best=(abs(th).min(),rf,th)
    T,lab=cut(Hex(h,(best[1],)*3),[0]); return np.array([cf(T,lab,(x,)) for x in xs])/best[2]*np.exp(-1j*xs*0)
def rev(X):
    n=len(X.W); Y=Hex.__new__(Hex); Y.__dict__.update(X.__dict__); Y.r=n-1-X.r; Y.c=n-1-X.c; Y.iw={k:n-1-v for k,v in X.iw.items()}; Y.ib={k:n-1-v for k,v in X.ib.items()}; return Y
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
    lawY=lambda c:np.real(np.fft.fft(c))/M
    for t in TS:
        c=gasC(t,42); p=lawY(c); s0=int(np.argmax(p)); C[t]=c      # raw labels: continuous in t. (Re-centring shifted labels by 1 for t>.5 and spoiled the fit.)
    print("RES tau",tau,"gas noise Y: most negative weight %.0e"%min(lawY(c).min() for c in C.values()),flush=True)
    for N in map(int,sys.argv[2:]):
      for m in (N-3,N,N+3):
        X=Hex(Hx(tau,.125),((3*N)//2,(3*N)//2,N)); acc=abs(cut(X,[-m,m])[0]-cut(rev(X),[-m,m])[0]).max(); Gs=data(N,m)
        global_=0; mis,u,s,n=fitall(Gs,.01); m0=fitall(Gs,.01,False)[0]; Q=np.array([[s[0],s[2]],[s[2],s[1]]]); z0=np.linalg.solve(Q,s[3:]); lo=fitall(Gs,3e-3)
        print("RES  N",N,"m",m,"accuracy %.0e"%acc,"data points",n,"max misfit %.4f"%mis,"(Q12=0: %.3f)"%m0,"| Q11 %.4f Q22 %.4f Q12 %.4f u %+d z0"%(Q[0,0],Q[1,1],Q[0,1],u),np.round(z0,4),"| min G %.0e"%min(G.min() for G in Gs),"| thr 3e-3: %d pts misfit %.3f"%(lo[3],lo[0]),flush=True)
