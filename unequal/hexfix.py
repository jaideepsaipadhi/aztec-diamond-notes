"""REGISTERED before the run (23 Dec 2026, late). Hexagon analogue of the shuffling mechanism.
Prediction: with a FIXED window (half side m=3) and FIXED tilts l, R_N(l) = log E e^{l(hbar-offset)} - log DG(l) - l c(t)
converges EXPONENTIALLY in N (as in the Aztec shuffling theorem), not like 1/N.
Pass: for tau=.5, t=.1, l in (1,2,4): |R_{N+2}-R_N| falls by a factor >= 30 from N=12 to N=32 (a 1/N or 1/N^2 law gives at most ~3 or ~7),
and the log of |R_{N+2}-R_N| is roughly linear in N. Fail otherwise."""
import sys,subprocess,math,numpy as np
sys.argv=['x','0.5','0.1','0.1']
import macro2 as M2; from macro2 import *
from macro4 import cth
def runfix(N,ls,m=3):
    X=Hex(Hx(tau,t),(N,)*3); co={}; fc=[(a,b,-a-b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]; cl=[(f[1]+2*f[2])%3 for f in fc]; nc=[cl.count(k) for k in range(3)]; off=0
    for f,k in zip(fc,cl):
        wt=1/(3*nc[k]); off+=wt*abs(f[2])/2
        for j in range(3*N):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: q=(X.iw[w],X.ib[b]); co[q]=co.get(q,0)+wt
    C=np.array([co.get((a,b),0) for a,b in zip(X.r.tolist(),X.c.tolist())]); L=np.array([0.]+list(ls))
    buf=np.array([len(X.W),len(X.r),len(L)],np.int32).tobytes()+X.r.astype(np.int32).tobytes()+X.c.astype(np.int32).tobytes()+X.v.astype(float).tobytes()+C.tobytes()+L.tobytes()
    o=np.frombuffer(subprocess.run(['/tmp/mdet','300'],input=buf,capture_output=True).stdout).reshape(-1,2); G=o[:,0]-o[0,0]-L*(N/2-off); return G[1:],(o[:,1]==o[0,1]).all()
if __name__=='__main__':
    ls=[1.,-1.,2.,-2.,4.,-4.]; c=cth(t,tau); R={}
    for N in range(12,35,2):
        G,s=runfix(N,ls); R[N]=np.array([g-LG(N,l,t)-l*c for l,g in zip(ls,G)]); print("N",N,"positive",s,"R",np.round(R[N],6),flush=True)
    for N in range(12,33,2): print("N",N,"|R_{N+2}-R_N| for l=+-1,+-2,+-4:",' '.join('%.2e'%v for v in abs(R[N+2]-R[N])))
