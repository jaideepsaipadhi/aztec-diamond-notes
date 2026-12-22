"""k pairs, all crossing: det K^-1(b_i,w_j) = integral of det S_z(zeta_i,eta_j) = theta(z+sum eta-sum zeta)/theta(z) * Cauchy product (Fay, exact). Laplace in 2k variables for every level. No free parameter."""
import numpy as np,itertools,sys
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,ctx
import hp
from fock import *
from mixed import rule
from shift import G
S=[((1/2,3/4),(1/2,5/8)),((3/8,5/8),(5/8,3/4)),((5/8,3/4),(3/8,1/2)),((1/2,),(1/2,)),((3/4,),(1/2,))]
hp.P.clear(); hp.P.update({'deep':(.35,(0.,.2,.45,.8),.13),'sym':(.5,(0.,.25,.5,.75),.1)}); hp.C[:]=list(itertools.product(sorted({p for a,_ in S for p in a}),sorted({r for _,b in S for r in b}))); ns=(32,64,128); ph=2*np.pi*np.arange(1,4)/7
DBG=False
def levels(f,s,n):
    k=len(s[0]); A=(f.a,f.b,f.g,f.b2); le=lambda x,u:np.log(np.abs(f.E(x,u))); bs=[(round(2*n*p)-1,2*n+1) for p in s[0]]; ws=[(0,round(2*n*(1-r))) for r in s[1]]; z=(-f.t+n*(f.g-f.b))%1
    Fb=[lambda u,e=f.ex(*b,n):-sum(q*le(x,u) for x,q in zip(A,e) if q) for b in bs]; Fw=[lambda u,e=f.ex(*w,n):sum(q*le(x,u) for x,q in zip(A,e) if q) for w in ws]; db=[f.d(*b) for b in bs]; dw=[f.d(*w) for w in ws]
    u=np.linspace(f.a+1e-3,f.g-1e-3,8001); v0=[u[F_(u).argmin()] for F_ in Fb]; u=np.linspace(f.b2-1+1e-3,f.b-1e-3,8001); v0+=[u[F_(u).argmin()] for F_ in Fw]; v0=np.array(v0); o={}; h=1e-3; N=2*k; e=np.eye(N)*h
    for lev in range(-6,7):
        def L(v):
            x,y=v[:k],v[k:]; t=sum(Fb[i](x[i])+np.log(f.th(-f.t+x[i]-db[i])) for i in range(k))+sum(Fw[j](y[j])+np.log(f.th(f.t+y[j]+dw[j])) for j in range(k))
            for i in range(k):
                for j in range(k): t-=le(x[i],y[j])
                for j in range(i): t+=le(x[i],x[j])+le(y[i],y[j])
            return t-np.pi*(lev+z+y.sum()-x.sum())**2/f.T
        v=v0.copy(); ok=False
        for _ in range(25):
            g=np.array([(L(v+a)-L(v-a))/(2*h) for a in e]); H=np.array([[(L(v+a+b)-L(v+a-b)-L(v-a+b)+L(v-a-b))/(4*h*h) for b in e] for a in e]); st=-np.linalg.solve(H,g); st*=min(1,.02/np.abs(st).max()); v=v+st
            if DBG: print(lev,_,v,st,np.linalg.eigvalsh(H))
            if np.abs(st).max()<1e-5: ok=True; break
        if ok: o[lev]=L(v)-.5*np.linalg.slogdet(H)[1]
    return o,z
if __name__=='__main__':
    J=[(k,n,m) for n in ns for k in hp.P for m in range(4)]
    with ProcessPoolExecutor(2) as ex: V=dict(zip(J,ex.map(hp.solve,J)))
    c=lambda q:acb(arb(q[0]),arb(q[1]))
    for k in hp.P:
        f=F(*hp.P[k])
        for s in S:
            d=rule(f,s)[1]; o=[]
            for n in ns:
                ctx.prec=250; D=[acb_mat([[c(V[k,n,m][hp.C.index((p,r))]) for r in s[1]] for p in s[0]]).det() for m in range(4)]; R=np.array([complex(D[m]/D[0]) for m in (1,2,3)]).conj(); lv,z=levels(f,s,n); ks=np.array(list(lv)); w=np.array(list(lv.values())); w=np.exp(w-w.max())
                den=np.array([G(z,x,f.T) for x in ph]); num=(w[:,None]*np.exp(1j*ks[:,None]*ph)).sum(0)/w.sum(); lead=np.array([G(z+d,x,f.T) for x in ph]); mis=lambda m:min(abs(m/den*np.exp(1j*ph*q)-R).max() for q in range(-4,5)); o.append((mis(lead),mis(num)))
            print(k,s,"leading",' '.join('%.4f'%x[0] for x in o),"| refined",' '.join('%.4f'%x[1] for x in o),flush=True)
