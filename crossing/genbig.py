"""Unsymmetric genus-1 weights with a deep gas facet: leading and refined misfit."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,ctx
import hp
from fock import *
from aztec import C,rate
from shift import G
from refined1 import levels
hp.P['deep']=(.35,(0.,.2,.45,.8),.13); f=F(*hp.P['deep']); ns=(32,64,128); U=[(1/2,1/2),(3/8,5/8),(5/8,5/8),(3/4,1/2)]; ph=2*np.pi*np.arange(1,4)/7
if __name__=='__main__':
    from gendepth import gap
    print("gap at centre %.4f"%gap(f,.5,.5)); J=[('deep',n,m) for n in ns for m in range(4)]
    with ProcessPoolExecutor(2) as ex: S=dict(zip(J,ex.map(hp.solve,J)))
    ctx.prec=130
    for c in U:
        Q=rate(f,*c); o=[]
        for n in ns:
            a=C.index(c); z=[acb(arb(S['deep',n,m][a][0]),arb(S['deep',n,m][a][1])) for m in range(4)]; R=np.array([complex(z[m]/z[0]) for m in (1,2,3)]).conj(); lv,zz=levels(f,*c,n); ks=np.array(list(lv)); w=np.array(list(lv.values())); w=np.exp(w-w.max())
            den=np.array([G(zz,x,f.T) for x in ph]); num=(w[:,None]*np.exp(1j*ks[:,None]*ph)).sum(0)/w.sum(); lead=np.array([G(zz+Q['sw']-Q['sb'],x,f.T) for x in ph]); mis=lambda m:min(abs(m/den*np.exp(1j*ph*q)-R).max() for q in range(-3,4)); o.append((mis(lead),mis(num)))
        print(c,"direct" if Q['direct'] else "crosses","leading",' '.join('%.4f'%x[0] for x in o),"| refined",' '.join('%.4f'%x[1] for x in o),flush=True)
