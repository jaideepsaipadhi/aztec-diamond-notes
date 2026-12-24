"""REGISTERED before the run. Steps 2-3 of RATIO.md (A), end to end, with a base tilt proportional to N.
G_N(l,l') = log E exp(l (S_F - off) + l' (h(f0) - N/2)), window half side m = N/4, l = lam N, extra cut twist l' at the centre face.
Prediction: c_N(l,l') = G_N(l,l') - G_N(l,0) - [LG(N,l+l') - LG(N,l)] is a LOCAL quantity: it agrees with the same quantity on the hexagon of
size 3N/2 with the same field (same m, same l) up to e^{-cN}.  LG = log sum over d in Z-N/2 of e^{l d - (2pi/tau)(d+t)^2}.
Pass: for lam=.25, l' = +-.5, +-1, the difference falls by a factor >= 20 from N=12 to N=24."""
import sys,subprocess,math,numpy as np
sys.argv=['x','0.5','0.1','0.1']
import macro2 as M2; from macro2 import *
def G(Nhex,m,l,lps,Nref):
    X=Hex(Hx(tau,t),(Nhex,)*3); co={}; fc=[(a,b,-a-b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]; cl=[(f[1]+2*f[2])%3 for f in fc]; nc=[cl.count(k) for k in range(3)]; off=0
    for f,k in zip(fc,cl):
        wt=1/(3*nc[k]); off+=wt*abs(f[2])/2
        for j in range(3*Nhex):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: q=(X.iw[w],X.ib[b]); co[q]=co.get(q,0)+wt
    cut={}
    for j in range(3*Nhex):
        w=(j,-j-1,0); b=(j+1,-j,0)
        if w in X.iw and b in X.ib: cut[(X.iw[w],X.ib[b])]=1.
    Cw=np.array([co.get((a,b),0) for a,b in zip(X.r.tolist(),X.c.tolist())]); Cc=np.array([cut.get((a,b),0) for a,b in zip(X.r.tolist(),X.c.tolist())])
    res=[]
    for lp in [0.]+list(lps):
        C=l*Cw+lp*Cc; L=np.array([0.,1.])
        buf=np.array([len(X.W),len(X.r),len(L)],np.int32).tobytes()+X.r.astype(np.int32).tobytes()+X.c.astype(np.int32).tobytes()+X.v.astype(float).tobytes()+C.tobytes()+L.tobytes()
        o=np.frombuffer(subprocess.run(['/tmp/mdet','300'],input=buf,capture_output=True).stdout).reshape(-1,2); res.append(o[1,0]-o[0,0]-lp*Nhex/2)
    return np.array([r-res[0] for r in res[1:]])
lps=[.5,-.5,1.,-1.]
for lam in (.25,):
    out=[]
    for N in (12,16,20,24):
        m=N//4; l=lam*N; c={}
        for Nh in (N,3*N//2):
            g=G(Nh,m,l,lps,N); c[Nh]=np.array([gi-(LG(Nh,l+lp,t)-LG(Nh,l,t)) for gi,lp in zip(g,lps)])
        out.append(abs(c[N]-c[3*N//2]).max()); print("N",N,"local term at N:",np.round(c[N],6),"at 3N/2:",np.round(c[3*N//2],6),flush=True)
    print("lam",lam,"difference of the local term, N vs 3N/2:",' '.join('%.2e'%x for x in out),"| factor %.1f"%(out[0]/out[-1]))
