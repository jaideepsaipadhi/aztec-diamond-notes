"""Third test of macro.md: window with equal weight of the three classes of faces, 300 bit determinants (mdet.c), constant c(t) from the formula."""
import sys,subprocess
import macro2 as M2; from macro2 import *
def cth(t,tau): return t-tau*sum((-1)**(n+1)*math.sin(6*math.pi*n*t)/math.sinh(3*math.pi*n*tau) for n in range(1,12))
def runm(N,lams):
    X=Hex(Hx(tau,t),(N,)*3); m=int(round(eps*N)); co={}; fc=[(a,b,-a-b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]; cl=[(f[1]+2*f[2])%3 for f in fc]; nc=[cl.count(k) for k in range(3)]; off=0
    for f,k in zip(fc,cl):
        wt=1/(3*nc[k]); off+=wt*abs(f[2])/2
        for j in range(3*N):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: q=(X.iw[w],X.ib[b]); co[q]=co.get(q,0)+wt
    C=np.array([co.get((a,b),0) for a,b in zip(X.r.tolist(),X.c.tolist())]); h=1e-3; L=np.array([0.,h,-h]+[l*N for l in lams])
    buf=np.array([len(X.W),len(X.r),len(L)],np.int32).tobytes()+X.r.astype(np.int32).tobytes()+X.c.astype(np.int32).tobytes()+X.v.astype(float).tobytes()+C.tobytes()+L.tobytes()
    o=np.frombuffer(subprocess.run(['/tmp/mdet','300'],input=buf,capture_output=True).stdout).reshape(-1,2); G=o[:,0]-o[0,0]-L*(N/2-off); return (G[1]-G[2])/(2*h),G[3:],(o[:,1]==o[0,1]).all()
if __name__=='__main__':
    r=limits(eps); lm=min(r); fr=(-.8,-.5,-.2,.2,.5,.8); c=cth(t,tau); print("RES tau",tau,"t",t,"eps %.3f"%eps,"lam_max %.3f"%lm,"c(t) formula %.7f"%c,flush=True)
    for N in map(int,ARGS[3:]):
        mean,G,s=runm(N,[f*lm for f in fr]); d=np.arange(-80,81)-N/2; w=np.exp(-2*math.pi/tau*(d+t)**2); mu=(d*w).sum()/w.sum(); R=np.array([g-LG(N,f*lm*N,t)-f*lm*N*c for f,g in zip(fr,G)]); od=[(R[5-i]-R[i])/2 for i in range(3)]; ev=[(R[5-i]+R[i])/2 for i in range(3)]
        print("RES N",N,"d up to %.2f"%(.8*lm*N*tau/4/math.pi),"| mean-DG-c: %.2e"%(mean-mu-c),"| lam/lam_max=.8,.5,.2: odd remainder "+" ".join("%.4f"%v for v in od),"| even remainder "+" ".join("%.4f"%v for v in ev),"| positive",s,flush=True)
