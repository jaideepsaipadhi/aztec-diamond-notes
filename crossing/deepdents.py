"""Replacement for the invalid unsymmetric rows ('gen': test face was outside the gas facet). Unsymmetric weights T=.35 with the centre deep in the facet (gap .169). Several and mixed dents, leading-order prediction."""
import numpy as np,itertools
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,acb_mat,ctx
import hp
from fock import *
from mixed import rule
from shift import G
S=[((1/2,3/4),(1/2,5/8)),((3/8,5/8),(5/8,3/4)),((5/8,3/4),(3/8,1/2)),((1/8,5/8),(1/8,5/8)),((1/8,1/4),(1/8,5/8)),((1/8,3/8),(1/4,3/8)),((1/8,3/8,3/4),(1/8,3/8,1/2))]
hp.P.clear(); hp.P['deep']=(.35,(0.,.2,.45,.8),.13); hp.C[:]=list(itertools.product(sorted({p for a,_ in S for p in a}),sorted({r for _,b in S for r in b}))); f=F(*hp.P['deep']); ns=(32,64,128); ph=2*np.pi*np.arange(1,4)/7
if __name__=='__main__':
    J=[('deep',n,m) for n in ns for m in range(4)]
    with ProcessPoolExecutor(2) as ex: V=dict(zip(J,ex.map(hp.solve,J)))
    ctx.prec=250; c=lambda q:acb(arb(q[0]),arb(q[1]))
    for s in S:
        M,d,gap=rule(f,s); o=[]; nl=[]
        for n in ns:
            D=[acb_mat([[c(V['deep',n,m][hp.C.index((p,r))]) for r in s[1]] for p in s[0]]).det() for m in range(4)]; R=np.array([complex(D[m]/D[0]) for m in (1,2,3)]).conj(); z=-f.t+n*(f.g-f.b); m=np.array([G(z+d,x,f.T)/G(z,x,f.T) for x in ph]); mis=lambda m:min(abs(m*np.exp(1j*ph*q)-R).max() for q in range(-4,5)); o.append(mis(m)); nl.append(mis(np.ones(3)))
        print(s,"matched",[(s[0][i],s[1][j]) for i,j in M],"shift %.4f"%d,"misfit",' '.join('%.4f'%x for x in o),"| if no shift",' '.join('%.3f'%x for x in nl),flush=True)
