import numpy as np, aztec, hp, jcheck
from flint import arb,ctx
from fock import *
from aztec import rate
rng=np.random.default_rng(11); L=[]
CC=[(1/8,1/8),(1/4,1/8),(1/8,1/4),(1/4,1/4),(3/8,1/8),(1/8,3/8),(1/2,1/8),(1/8,1/2),(5/8,1/8),(1/8,5/8),(3/4,1/8),(1/8,3/4)]
while len(L)<6:
    a=np.sort(rng.random(4)); a-=a[0]
    if min(np.diff(np.r_[a,1]))<.05: continue
    T=rng.uniform(.4,1.2); f=F(T,tuple(a),.1)
    for p,r in CC:
        try: R=rate(f,p,r)
        except ValueError: continue
        if R['direct'] and R['sb']>0 and R['sw']>0 and R['sb']<a[1] and R['H']<-.1 and .02<R['rate']<.3: L.append(((T,tuple(a),.1),p,r,R)); break
for m,(par,p,r,R) in enumerate(L):
    hp.P['x%d'%m]=par; hp.C[:]=[(p,r)]; f=F(*par); o=[]
    for n in (16,32,48,64):
        z=hp.solve(('x%d'%m,n,0)); j=jcheck.Jhp(f,n,(round(2*n*p)-1,2*n+1),(0,round(2*n*(1-r)))); o.append(abs(float(arb(z[0][0])/j)-1))
    print("angles",np.round(par[1],2),"T %.2f p,r %g %g H %.2f rate %.4f | rel err of J:"%(par[0],p,r,R['H'],R['rate']),' '.join('%.1e'%x for x in o),"| slope %.4f"%((np.log(o[0]/o[-1])-.5*np.log(4))/48),flush=True)
