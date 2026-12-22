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
def Jhp(f,n,b,w,N=1200):   # same integral in ball arithmetic, any circle round a inside (delta-1,beta)
    from flint import acb
    ctx.prec=30*n+300; pi=arb.pi(); q=(-pi*arb(f.T)).exp(); eb,ew=f.ex(*b,n),f.ex(*w,n); A=(f.a,f.b,f.g,f.b2); r=arb(.5*min(f.b-f.a,f.a-f.b2+1)); s=acb(0)
    E=lambda u: sum(((-1)**k*2*(q**(arb(2*k+1)**2/4))*((2*k+1)*pi*u).sin() for k in range(16)),acb(0))/sum(((-1)**k*2*(q**(arb(2*k+1)**2/4))*(2*k+1)*pi for k in range(16)),arb(0))
    th=lambda z: 1+sum((2*q**(k*k)*(2*pi*k*z).cos() for k in range(1,16)),acb(0))
    dd=lambda v: sum((arb(k)*arb(x) for k,x in zip(f.ex(*v,0),A)),arb(0)); db,dw=dd(b),dd(w)   # exact offsets
    for m in range(N):
        e=(acb(2*m+1)/N).exp_pi_i(); u=arb(f.a)+r*e; v=th(arb(f.t)+u+dw)*th(-arb(f.t)+u-db)*r*e
        for x,p,q_ in zip(A,eb,ew): v=v*E(u-arb(x))**(q_-p)
        s+=v
    return -(s/N).real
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
