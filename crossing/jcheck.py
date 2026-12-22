"""Theorem check: K^{-1}(b,w) vs J = -(1/2 pi i) oint_a g_{b,w}.  Also h(u*) > h(v*) (hypothesis H) on random angles, and the indicator for corner pairs."""
import numpy as np,json
from flint import arb,ctx
from hp import solve
from fock import *
from aztec import P,C,rate
def J(f,n,b,w):
    eb,ew=f.ex(*b,n),f.ex(*w,n); A=(f.a,f.b,f.g,f.b2); N=4000; ph=np.exp(2j*np.pi*(np.arange(N)+.5)/N); best=None
    r=.5*(f.b-f.a); u=f.a+r*ph; v=f.th(f.t+u+f.d(*w))*f.th(-f.t+u-f.d(*b)); l=sum((q-p)*np.log(f.E(x,u).astype(complex)) for x,p,q in zip(A,eb,ew)); m=l.real.max()
    return -(v*np.exp(l-m)*r*ph).mean().real, m
if __name__=='__main__':
    for k in P:
        f=F(*P[k]); Q=json.load(open('prereg_aztec.json'))[k]
        for n in (16,32,64):
            z=solve((k,n,0)); ctx.prec=200; o=[]
            for c,(re,_) in zip(C,z):
                p,r=c; j,m=J(f,n,(round(2*n*p)-1,2*n+1),(0,round(2*n*(1-r)))); o.append(float(arb(re)/(arb(j)*arb(m).exp()))-1)
            print(k,n,' '.join('%s%.1e'%('D' if Q['%g %g'%c]['direct'] else 'b',x) for c,x in zip(C,o)),flush=True)
    rng=np.random.default_rng(1); bad=0; tot=0; mn=9
    for _ in range(300):
        a=np.sort(rng.random(4)); a-=a[0]
        if min(np.diff(np.r_[a,1]))<.05: continue
        f=F(rng.uniform(.3,1.5),tuple(a),0.)
        for p,r in rng.uniform(.05,.95,(5,2)):
            H=rate(f,p,r)['H']; tot+=1; bad+=H<=0; mn=min(mn,H)
    print("H fails",bad,"of",tot,"min",mn)
