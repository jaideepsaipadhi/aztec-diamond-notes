"""Is the twisted-integral formula exact up to e^{-kappa n}?  Real twist: K_s has weights e^{+-s} on the cut (all positive => well-conditioned moment generating functions). Everything (weights, kernel, integral) in high precision."""
import numpy as np,sys,pickle
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,arb_mat,ctx
from fock import F
PR={'deep':(.35,(0.,.2,.45,.8),.13),'sym':(.5,(0.,.25,.5,.75),.1)}
class H:     # high-precision genus-1 functions, angles/T/t taken as exact doubles
    def __init__(s,par):
        T,s.ang,t=par; s.T=arb(T); s.t=arb(t); s.pi=arb.pi(); s.q=(-s.pi*s.T).exp(); s.A=[arb(x) for x in s.ang]; s.N=int((ctx.prec*.7/(3.14*T))**.5)+3
        s.c0=sum(((-1)**k*2*(s.q**(arb((2*k+1)**2)/4))*(2*k+1)*s.pi for k in range(s.N)),arb(0)); s.a1=[(-1)**k*2*(s.q**(arb((2*k+1)**2)/4)) for k in range(s.N)]; s.b1=[2*s.q**(k*k) for k in range(1,s.N)]
    def E(s,d): return sum((c*((2*k+1)*s.pi*d).sin() for k,c in enumerate(s.a1)),acb(0) if isinstance(d,acb) else arb(0))/s.c0     # E(x,u), d=u-x
    def th(s,v): return 1+sum((c*(2*(k+1)*s.pi*v).cos() for k,c in enumerate(s.b1)),acb(0) if isinstance(v,acb) else arb(0))
f0=F(1.,(0,.25,.5,.75),0.)
def off(h,e): return sum((arb(k)*x for k,x in zip(e,h.A)),arb(0))
def exact(a):
    key,n,S,pairs=a; ctx.prec=30*n+400; h=H(PR[key]); d=lambda i,j: off(h,f0.ex(i,j,0)); thc={}
    def th(i,j):
        if (i,j) not in thc: thc[i,j]=h.th(h.t+d(i,j))
        return thc[i,j]
    Es={(1,1):h.E(h.A[1]-h.A[0]),(-1,1):h.E(h.A[2]-h.A[1]),(-1,-1):h.E(h.A[3]-h.A[2]),(1,-1):h.E(h.A[0]-h.A[3])}; es=arb(S).exp(); rs=sorted({r for _,r in pairs}); nc=n+len(rs); wj=[round(2*n*(1-r)) for r in rs]; Z=arb(0)
    def k_(i,j,a,b):
        v=Es[a,b]/(th(i+a,j)*th(i,j+b))
        if S and min(i,i+a)==n and (2*j+b)/2<n+.5: v=v*(es if a>0 else 1/es)
        return v
    prev=None; top=[]
    for i in range(0,2*n+1,2):
        cur=[]
        if i<2*n: r0=np.array([Z]*nc,dtype=object); r0[i//2]=arb(1); cur.append(r0)
        else: rows=[]
        for l,j in enumerate(range(2,2*n+1,2)):
            v=np.array([Z]*nc,dtype=object)
            if i==0 and j in wj: v[n+wj.index(j)]=arb(1)
            if prev is not None: v=v-prev[l]*k_(i,j,-1,-1)-prev[l+1]*k_(i,j,-1,1)
            if i<2*n: cur.append((v-cur[l]*k_(i,j,1,-1))*(1/k_(i,j,1,1)))
            else: rows.append(v)
        if i<2*n: top.append(cur[-1]); prev=cur
    X=arb_mat([list(r[:n]) for r in rows]).solve(arb_mat([[-x for x in r[n:]] for r in rows])); o=[]
    for p,r in pairs:
        c=rs.index(r); t=top[round(n*p)-1]; s=t[n+c]
        for q in range(n): s=s+t[q]*X[q,c]
        assert s.rel_accuracy_bits()>100; o.append(s.str(60,radius=False))
    return o
def integral(a):       # (I(s)/I(0)) / (Theta^s(z)/Theta(z)), closed contours of the THEOREM: zeta on two vertical loops (s_b and delta), eta on two (s_w and g)
    key,n,S,(p,r),loops,N=a; ctx.prec=300; h=H(PR[key]); g=F(*PR[key]); b=(round(2*n*p)-1,2*n+1); w=(0,round(2*n*(1-r))); eb,ew=f0.ex(*b,n),f0.ex(*w,n); z=-h.t+n*(h.A[2]-h.A[1]); z=z-round(float(z)); I=acb(0,1); db,dw=off(h,f0.ex(*b,0)),off(h,f0.ex(*w,0))
    A=PR[key][1]; le=lambda x,u:np.log(np.abs(g.E(x,u))); u=np.linspace(A[0]+1e-3,A[2]-1e-3,20001); sb=u[(-sum(e*le(x,u) for x,e in zip(A,eb) if e)).argmin()]; u=np.linspace(A[3]-1+1e-3,A[1]-1e-3,20001); sw=u[sum(e*le(x,u) for x,e in zip(A,ew) if e).argmin()]
    def line(c,e,sg,isb):
        P=[];V=[]
        for m in range(N):
            y=(arb(2*m+1)/(2*N)-arb(1)/2)*h.T; pnt=acb(arb(float(c)),y); v=acb(1)
            for x,q in zip(h.A,e):
                if q: v=v*h.E(pnt-x)**(sg*q)
            v=v*(h.th(-h.t+pnt-db) if isb else h.th(h.t+pnt+dw)); P.append(pnt); V.append(v)
        return P,V
    ZB,VB=line(sb,eb,-1,1); ZW,VW=line(sw,ew,1,0); K=range(-9,10); wt=[]; out=[]
    mz=max(abs(v) for v in VB); mw=max(abs(v) for v in VW); keep=lambda P,V,m:[(p_,v) for p_,v in zip(P,V) if abs(v)>m*arb(10)**-45]
    B_,W_=keep(ZB,VB,mz),keep(ZW,VW,mw)
    # separate variables: Theta^s(z+eta-zeta) kept as is
    tot=[acb(0),acb(0)]
    for x,vx in B_:
        for y,vy in W_:
            c=vx*vy/h.E(y-x); v=z+y-x
            G=[(-h.pi*(k+v)*(k+v)/h.T).exp() for k in K]
            tot[0]+=c*sum(G,acb(0)); tot[1]+=c*sum((G[i]*(arb(-S)*k).exp() for i,k in enumerate(K)),acb(0))
    return str((tot[1]/tot[0]).real.str(50,radius=False))
