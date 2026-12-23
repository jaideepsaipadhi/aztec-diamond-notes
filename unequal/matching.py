"""W_j for many paths (two equal sides), 120 digits: centre and curvature of log W_j at its top against the two-gas data: j* = 2H - l2, -(log W)'' = q/2 (g2pred.full).
Then total variation between the threshold law  W_j exp(-s(m+j/2+z)^2)  and the two-gas law. usage: tau a1,a2,a3 ..."""
import sys,time
ARG=sys.argv[1:]; sys.argv=['x']
import numpy as np, math
from flint import arb,acb,acb_mat,arb_mat,ctx
ctx.dps=600
from g2pred import full
from pinch import crit
import dressed3 as D3
D3.ctx.dps=600
import importlib
pi=arb.pi(); I=acb(0,1)
def Wj(a,tau,t,jm,n):
    D3.pi=pi; A6=[arb(1)/6,arb(1)/2,arb(5)/6]; P=[A6[0]+1,A6[1],A6[2]+1]; Q=[A6[0],A6[1]+1,A6[2]]
    qh=(-pi*arb(tau)/2).exp(); c=[(-1)**k*2*qh**((arb(k)+arb(1)/2)**2) for k in range(24)]; d0=sum(x*(2*k+1)*pi/2 for k,x in enumerate(c)); eh=lambda u:sum((x*((2*k+1)*pi*u/2).sin() for k,x in enumerate(c)),acb(0))/d0
    th=arb(5)/6 if a[0]==a[1] else arb(float(crit(a,tau)[0])); u=[th+I*arb(tau)*(arb(2*k+1)/(2*n)) for k in range(n)]
    G=[ (lambda z:(eh(z)))(0) if False else np.prod([ (eh(x-Q[k])/eh(x-P[k]))**int(round(2*a[k])) for k in range(3)]) for x in u]
    # convolution part with an auxiliary theta parameter z0; W_j = e_j * Th(z0)/Th(z0+j/2)
    z0=arb('0.17'); Th=lambda v:sum(((-2*pi*(k+v)**2/arb(tau)).exp() for k in range(-14,15)),acb(0)); dv=arb(tau)/n; ker=[None]*(2*n)
    for s in range(-n+1,n): w=1+I*dv*s; ker[s]=Th(z0+w/2)/(Th(z0)*eh(w))
    sg=1 if float((G[n//2]).real)>0 else -1; g=[(sg*x).real.sqrt() if float((sg*x).real)>0 else None for x in G]
    assert all(x is not None for x in g)
    M=acb_mat(n,n,[g[x]*ker[y-x]*g[y]*dv/(2*pi) for x in range(n) for y in range(n)])
    # power sums -> elementary symmetric functions
    p=[];A=M
    for k in range(jm): p.append(A.trace()); A=A*M
    e=[acb(1)]
    for k in range(1,jm+1): e.append(sum(((-1)**(i-1)*e[k-i]*p[i-1] for i in range(1,k+1)),acb(0))/k)
    return [ (e[j]*Th(z0)/Th(z0+arb(j)/2)).real for j in range(jm+1)]
if __name__=="__main__":
    tau=float(ARG[0]); t=.2
    for s in ARG[1:]:
        a=tuple(int(x) for x in s.split(',')); T0=time.time(); r=full(tau,a); l2=a[0]+a[2]-a[1]; js=2*r['H']-l2; jm=int(js+7); W=Wj(a,tau,t,jm,64); lw=np.array([float(x.log()) for x in W]); rel=max(float(x.rad()/x.mid()) for x in W); j0=int(round(js)); k0=max(1,min(j0-3,jm-6)); xs=np.arange(k0,k0+7); LG=lambda x:float(__import__('mpmath').log(__import__('mpmath').barnesg(x+1))); pf=np.polyfit(xs-js,[lw[x]-LG(int(x)) for x in xs],6)
        import mpmath as mp_; g1=float(mp_.diff(lambda x:mp_.log(mp_.barnesg(x+1)),js)); g2=float(mp_.diff(lambda x:mp_.log(mp_.barnesg(x+1)),js,2)); D1=pf[-2]+g1; D2=2*pf[-3]+g2; cen=js-D1/D2; d2=D2   # smooth interpolation of log W_j (Barnes part exact) at j = js
        S=2*np.pi/tau; z=t-l2/2; P1={};P2={}; q=r['q']; Qm=np.array([[S+q,S-q],[S-q,S+q]])/2; zz=np.array([r['H']+t,-r['H']+t])
        for j in range(jm+1):
            for m in range(int(-z-j/2)-7,int(-z-j/2)+8): P1[m,m+j]=lw[j]-S*(m+j/2+z)**2
        mx=max(P1.values()); P1={k:math.exp(v-mx) for k,v in P1.items()}; Z=sum(P1.values())
        for (k1,k2) in P1: v=np.array([k1-l2,k2])+zz; P2[k1,k2]=math.exp(-.5*v@Qm@v)
        Z2=sum(P2.values()); tv=.5*sum(abs(P1[k]/Z-P2[k]/Z2) for k in P1)
        print("RES tau",tau,"a",a,"F(th) %.1f"%crit(a,tau)[1],"| j*: from W %.5f, 2H-l2 = %.5f, diff %.1e"%(cen,js,cen-js),"| curvature: -d2 log W %.5f, q/2 %.5f, diff %.1e"%(-d2,q/2,-d2-q/2),"| TV of the two laws %.1e"%tv,"| rel.rad %.0e  %.0fs"%(rel,time.time()-T0),flush=True)
