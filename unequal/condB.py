"""REGISTERED before the run. Test of (B), conditional independence of the local configuration and the facet height.
Twist by e^{i theta h(f*)} with f* a face of the facet at distance about N/4 from a fixed window around the centre, cut from f* to the side.
Prediction (B): the twisted edge probabilities E[1_e e^{i theta h(f*)}]/E[e^{i theta h(f*)}] for edges e in the window (half side 2)
do not depend on theta up to an error that decays EXPONENTIALLY in N (as e^{-cN}).
Pass: max over window edges and theta in {1,2,3} of |p_e(theta)-p_e(0)| falls by a factor >= 30 from N=10 to N=26 (regular hexagon, tau=.5, t=.1)."""
import sys,math,numpy as np
sys.argv=['x','0.5']
from hexdd import *
def run(N,thetas,tau=.5,t=.1,m=2):
    X=Hex(Hx(tau,t),(N,)*3); n=len(X.W); K0=np.zeros((n,len(X.B)),complex); K0[X.r,X.c]=X.v
    fs=(int(round(N/4)),-int(round(N/4)),0)     # face of the facet away from the centre
    cut=[]
    for j in range(3*N):
        w=(fs[0]+j,fs[1]-j-1,fs[2]); b=(fs[0]+j+1,fs[1]-j,fs[2])
        if w in X.iw and b in X.ib: cut.append((X.iw[w],X.ib[b]))
    win=[(r,c) for r,c in zip(X.r,X.c) if max(abs(x) for x in X.W[r])<=m]
    out=[]
    for th in [0.]+list(thetas):
        K=K0.copy()
        for r,c in cut: K[r,c]*=np.exp(1j*th)
        Ki=np.linalg.inv(K); out.append(np.array([K[r,c]*Ki[c,r] for r,c in win]))
    return max(abs(o-out[0]).max() for o in out[1:])
for N in range(10,27,4): print("N",N,"max change of window edge probabilities under the twist: %.2e"%run(N,(1.,2.,3.)),flush=True)
