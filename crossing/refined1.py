"""Genus 1: same refined, parameter-free finite-n prediction (separate saddle for every level k)."""
import numpy as np,itertools
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,ctx
import hp
from fock import *
from aztec import P,C
from shift import G
ph=2*np.pi*np.arange(1,4)/7; KS=range(-4,5)
def levels(f,p,r,n):
    b=(round(2*n*p)-1,2*n+1); w=(0,round(2*n*(1-r))); eb,ew=f.ex(*b,n),f.ex(*w,n); A=(f.a,f.b,f.g,f.b2); z=-f.t+n*(f.g-f.b); le=lambda x,u:np.log(np.abs(f.E(x,u))); db,dw=f.d(*b),f.d(*w)
    Fb=lambda u:-sum(e*le(x,u) for x,e in zip(A,eb) if e); Fw=lambda u:sum(e*le(x,u) for x,e in zip(A,ew) if e); u=np.linspace(f.a+1e-3,f.g-1e-3,8001); q0=u[Fb(u).argmin()]; u=np.linspace(f.b2-1+1e-3,f.b-1e-3,8001); y0=u[Fw(u).argmin()]*1.
    y0=u[Fw(u).argmin()]; o={}; s=3e-4
    for k in KS:
        L=lambda v: Fb(v[0])+Fw(v[1])+np.log(f.th(f.t+v[1]+dw)*f.th(-f.t+v[0]-db))-le(v[0],v[1])-np.pi*(k+z%1+v[1]-v[0])**2/f.T
        v=np.array([q0,y0]); e=np.eye(2)*s
        for _ in range(15):
            g=np.array([(L(v+e[i])-L(v-e[i]))/(2*s) for i in (0,1)]); H=np.array([[(L(v+e[i]+e[j])-L(v+e[i]-e[j])-L(v-e[i]+e[j])+L(v-e[i]-e[j]))/(4*s*s) for j in (0,1)] for i in (0,1)]); st=-np.linalg.solve(H,g); st*=min(1,.02/np.abs(st).max()); v=v+st
            if np.abs(st).max()<1e-8: break
        if f.a<v[0]<f.g and f.b2-1<v[1]<f.b: o[k]=L(v)-.5*np.log(abs(np.linalg.det(H)))
    return o,z%1
if __name__=='__main__':
    ns=(32,64,128); J=[(k,n,m) for n in ns for k in P for m in range(4)]; U=[(1/2,1/2),(3/8,5/8),(5/8,5/8),(3/4,1/2)]
    with ProcessPoolExecutor(2) as ex: S=dict(zip(J,ex.map(hp.solve,J)))
    ctx.prec=130
    for k in P:
        f=F(*P[k])
        for c in U:
            o=[]
            for n in ns:
                a=C.index(c); z=[acb(arb(S[k,n,m][a][0]),arb(S[k,n,m][a][1])) for m in range(4)]; R=np.array([complex(z[m]/z[0]) for m in (1,2,3)]).conj(); lv,zz=levels(f,*c,n); ks=np.array(list(lv)); w=np.array(list(lv.values())); w=np.exp(w-w.max())
                num=(w[:,None]*np.exp(1j*ks[:,None]*ph)).sum(0)/w.sum(); den=np.array([G(zz,x,f.T) for x in ph]); sb=None
                from aztec import rate
                Q=rate(f,*c); lead=np.array([G(zz+Q['sw']-Q['sb'],x,f.T) for x in ph])/den; mis=lambda m:min(abs(m*np.exp(1j*ph*q)-R).max() for q in range(-3,4)); o.append((mis(lead),mis(num/den)))
            print(k,c,"leading"," ".join('%.4f'%x[0] for x in o),"| refined"," ".join('%.4f'%x[1] for x in o),flush=True)
