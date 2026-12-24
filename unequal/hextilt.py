"""REGISTERED before the run. Step 1 of RATIO.md (A) for the hexagon: under the window tilt e^{l S_F} with window half side m = N/4 and l = lam N,
edge probabilities in the central box (half side 2) converge EXPONENTIALLY in N (to those of the full lattice with the smooth field).
Pass: for lam = .25 and .5 the largest change from N to N+4 falls by a factor >= 20 from N=12 to N=28 (regular hexagon, tau=.5, t=.1)."""
import sys,math,numpy as np
sys.argv=['x','0.5']
from hexdd import *
def probs(N,lam,tau=.5,t=.1):
    X=Hex(Hx(tau,t),(N,)*3); m=N//4; co={}; fc=[(a,b,-a-b) for a in range(-m,m+1) for b in range(-m,m+1) if abs(a+b)<=m]; cl=[(f[1]+2*f[2])%3 for f in fc]; nc=[cl.count(k) for k in range(3)]
    for f,k in zip(fc,cl):
        wt=1/(3*nc[k])
        for j in range(3*N):
            w=(f[0]+j,f[1]-j-1,f[2]); b=(f[0]+j+1,f[1]-j,f[2])
            if w in X.iw and b in X.ib: q=(X.iw[w],X.ib[b]); co[q]=co.get(q,0)+wt
    C=np.array([co.get((a,b),0) for a,b in zip(X.r.tolist(),X.c.tolist())]); v=X.v*np.exp(lam*N*C)
    n=len(X.W); K=np.zeros((n,len(X.B))); K[X.r,X.c]=v; Ki=np.linalg.inv(K)
    return {(tuple(X.W[r]),tuple(X.B[c])):v[i]*Ki[c,r] for i,(r,c) in enumerate(zip(X.r,X.c)) if max(abs(x) for x in X.W[r])<=2}
for lam in (.25,.5):
    P={N:probs(N,lam) for N in range(12,33,4)}
    d=[max(abs(P[N+4][e]-P[N][e]) for e in P[N]) for N in range(12,29,4)]
    print("lam",lam,"max change of central edge probabilities N->N+4, N=12..28:",' '.join('%.2e'%x for x in d),"| factor 12->28: %.1f"%(d[0]/d[-1]),flush=True)
# --- Result of test 1: FAILED (factor 4.8). Reason found after the run: with m = N/4 and l = lam N the field itself depends on N
# (curvature about lam/N per face), so the comparison N -> N+4 measures the O(1/N) response of the gas to a changing field, not the
# error of the parametrix. The claim is K_l^{-1} = Q_N + O(e^{-cN}) with the N-dependent full-lattice kernel Q_N.
# --- Test 2, REGISTERED before its run: same field at all N (window half side m=6 fixed, l = 6 and 12 fixed), N = 16..36.
# Pass: max change N -> N+4 falls by a factor >= 100 from N=16 to N=32.
