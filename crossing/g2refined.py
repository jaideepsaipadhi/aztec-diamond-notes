"""Refined, parameter-free finite-n prediction: write theta(z+A(eta)-A(zeta)) = c sum_k exp(-pi v^T Y^-1 v), v=k+z+A(eta)-A(zeta), and do Laplace separately for every level k."""
import numpy as np,pickle,itertools,sys
from g2test import *
from scipy.interpolate import CubicSpline
V=pickle.load(open('g2data.pkl','rb')); f=F2(**PAR,L=LV); g=F2(**PAR,L=5); ctx.prec=130; c=lambda t:acb(arb(t[0]),arb(t[1])); ph=2*np.pi*np.array(Q)/7; Yi=np.linalg.inv(f.Y)
def spl(lo,hi,N=1500):       # splines on an open arc of A0 in the angle q, x=tan q
    a,b=np.arctan(lo),np.arctan(hi); b+=np.pi if b<a else 0; e=(b-a)*.004; q=np.linspace(a+e,b-e,N); x=np.tan(q); As=np.unwrap(np.array([f.A(v) for v in x]),axis=0,period=1)
    lE=np.array([np.log(np.abs(f.E(y,x)))-.5*np.log(1+x*x) for y in f.ang]).T; return a+e,b-e,CubicSpline(q,As),CubicSpline(q,lE)
qb0,qb1,Ab,lb=spl(f.a,f.g); qw0,qw1,Aw,lw=spl(f.b2,f.b); KS=[k for k in itertools.product(range(-3,4),repeat=2)]
def thl(v): return np.log(f.th(v))
def levels(p,r,n):
    b=(round(2*n*p)-1,2*n+1); w=(0,round(2*n*(1-r))); eb,ew=np.array(f.ex(*b,n),float),np.array(f.ex(*w,n),float); z=-f.t+n*(f.Aab[2]-f.Aab[1]); z=(z+.5)%1-.5; db,dw=f.d(*b),f.d(*w)
    eb0=np.where(eb==0,0,eb); q=np.linspace(qb0,qb1,4001); q0=q[(-(lb(q)*eb0).sum(1)).argmin()]; y=np.linspace(qw0,qw1,4001); y0=y[(lw(y)*ew).sum(1).argmin()]
    def L(v,k):
        a,h=v; u=np.array(k)+z+Aw(h)-Ab(a); return -(lb(a)*eb).sum()+(lw(h)*ew).sum()+thl(f.t+Aw(h)+dw)+thl(-f.t+Ab(a)-db)-np.log(abs(np.sin(h-a))*1.)-lnE(a,h)-np.pi*u@Yi@u
    def lnE(a,h): x,yv=np.tan(a),np.tan(h); return np.log(abs(g.E(x,yv)/(yv-x)))
    out={}; s=5e-4
    for k in KS:
        v=np.array([q0,y0])
        for _ in range(12):
            e=np.eye(2)*s; gr=np.array([(L(v+e[i],k)-L(v-e[i],k))/(2*s) for i in (0,1)]); H=np.array([[(L(v+e[i]+e[j],k)-L(v+e[i]-e[j],k)-L(v-e[i]+e[j],k)+L(v-e[i]-e[j],k))/(4*s*s) for j in (0,1)] for i in (0,1)]); st=-np.linalg.solve(H,gr); st*=min(1,.03/np.abs(st).max()); v=v+st
            if np.abs(st).max()<1e-7: break
        if not(qb0<v[0]<qb1 and qw0<v[1]<qw1): continue
        out[k]=L(v,k)-.5*np.log(abs(np.linalg.det(H)))
    return out,z
if __name__=='__main__':
    for i,(p,r) in enumerate(D[1:],1):
        print("p,r",p,r)
        for n in map(int,sys.argv[1:]):
            R=np.array([complex(c(V[n,q][i])/c(V[n,(0,0)][i])) for q in Q]).conj(); lv,z=levels(p,r,n); ks=np.array(list(lv)); w=np.array(list(lv.values())); w=np.exp(w-w.max()); num=(w[:,None]*np.exp(1j*ks@ph.T)).sum(0)/w.sum()
            v=f.k+z; w0=np.exp(-np.pi*np.einsum('ai,ij,aj->a',v,Yi,v)); den=(w0[:,None]*np.exp(1j*f.k@ph.T)).sum(0)/w0.sum(); m=num/den; pl=np.array(pred(f,p,r,n))
            mis=lambda m:min(abs(m*np.exp(1j*ph@np.array(k))-R).max() for k in itertools.product((-2,-1,0,1,2),repeat=2)); print("   n %3d leading-order misfit %.4f  refined misfit %.4f"%(n,mis(pl),mis(m)),flush=True)
