"""(1) Fourier coefficients of -log|f(iv)|, f = Eh(u)/Eh(u-1), period tau: (pi/tau) tanh(K/2)/K, K = 2 pi|k|/tau (k=0: pi/(2 tau)).
(2) log W at j = j* (interpolated, Barnes part exact) for scaled shapes: fit A0 N^2 + A1 + c log N + d/N^2; expected c = -1/12 = -.083333.
(3) effective force on gamma outside the arc and density inside, from the double zero form (no further zero): sign check through W: ratio W_{j+1}/W_j decreasing (log-concavity of e_j)."""
import sys; sys.path.insert(0,'../hexproof')
import numpy as np
from hexinv import Hx
for tau in (.3,.6,1.5):
    h=Hx(tau,.2); n=4096; v=tau*(np.arange(n)+.5)/n; f=-np.log(abs(h.Eh(0.,1j*v)/h.Eh(0.,1j*v-1))); r=[]
    for k in range(5):
        K=2*np.pi*k/tau; c=(f*np.cos(K*v)).mean(); e=(np.pi/tau)*(np.tanh(K/2)/K if k else .5); r.append(c/e-1)
    print("tau",tau,"max of |-log| ratio-1 for k=0..4: %.1e (midpoint rule with a log singularity: O(1/n))"%max(map(abs,r)))
import matching as Mt, mpmath as mp, math
from g2pred import full
LG=lambda x:mp.log(mp.barnesg(x+1))
for tau,base,sc in ((.4,(12,12,8),(1,2,3,4,6)),(.6,(20,20,14),(1,2,3,4)),(.3,(12,12,7),(1,2,3,4))):
    L=[]
    # accurate j*/N from the curve would limit the test; use the maximum of the interpolated log W instead (differs by O(1/N): effect O(1/N^2) on the value)
    for s in sc:
        a=tuple(s*x for x in base); js=2*full(tau,a)['H']-(a[0]+a[2]-a[1]) if s==1 else L[0][2]*s; jm=int(js+7); W=Mt.Wj(a,tau,.2,jm,64); lw=[mp.mpf(str(x.log().mid().str(40,radius=False))) for x in W]; k0=max(1,min(int(round(js))-3,jm-6)); xs=range(k0,k0+7); Y=[lw[x]-LG(x) for x in xs]
        P=lambda t:sum(Y[i]*mp.fprod((t-xs[m])/mp.mpf(xs[i]-xs[m]) for m in range(7) if m!=i) for i in range(7)); g=lambda t:P(t)+LG(t); t0=mp.findroot(mp.diff if False else (lambda t:mp.diff(g,t)),js); L.append((s,g(t0),js))
    A=mp.matrix([[mp.mpf(s)**2,1,mp.log(s),mp.mpf(s)**-2][:4] for s,_,_ in L[-4:]]); b=mp.matrix([y for _,y,_ in L[-4:]]); x=mp.lu_solve(A,b); print("tau",tau,base,"scales",[l[0] for l in L[-4:]],"| coefficient of log N: %.5f (expected -0.08333)"%float(x[2]))
