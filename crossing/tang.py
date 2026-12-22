import numpy as np
from math import erfc,sqrt
from concurrent.futures import ProcessPoolExecutor
from flint import arb,acb,ctx
import hp
from fock import *
from jcheck import Jhp
from hx import lam
from mixed import Tt
hp.C[:]=[(3/8,1/4),(1/4,1/8),(1/2,1/8)]
hp.P.clear(); T0=Tt(3/8,1/4); hp.P.update({'tan':(T0,(0.,.25,.5,.75),.1),'half':(.5,(0.,.25,.5,.75),.1)})
def r_signed(f,p,r):   # (saddle gap)>=0 and sign: + crossed
    Lb,Lw=lam(f,(p,0,1-p,-1)),lam(f,(0,-r,1,-(1-r))); a=np.linspace(1e-4,.4999,40001); b=np.linspace(-.2499,.2499,40001); u=np.linspace(1e-4,.2499,40001); sb=a[Lb(a).argmax()]; sw=b[Lw(b).argmin()]; return (Lw(u)-Lb(u)).min()-(Lw(b).min()-Lb(a).max()),(1 if sb<sw else -1)
def j(a): k,n=a; f=F(*hp.P[k]); return [str(Jhp(f,n,(round(2*n*p)-1,2*n+1),(0,round(2*n*(1-r))),900).str(40,radius=False)) for p,r in hp.C]
if __name__=='__main__':
    ns=(32,64,128,192); A=[(k,n) for n in ns for k in hp.P]
    with ProcessPoolExecutor(2) as ex: JJ=dict(zip(A,ex.map(j,A))); V=dict(zip([(k,n,m) for k,n in A for m in (0,2)],ex.map(hp.solve,[(k,n,m) for k,n in A for m in (0,2)])))
    ctx.prec=200
    for k in hp.P:
        for i,(p,r) in enumerate(hp.C):
            g,s=r_signed(F(*hp.P[k]),p,r); o=[]; z=[]
            for n in ns: K0=arb(V[k,n,0][i][0]); o.append(float(K0/arb(JJ[k,n][i]))); q=V[k,n,2][i]; z.append(float(abs(acb(arb(q[0]),arb(q[1]))/K0-1)))
            print(k,"p,r",p,r,"signed r %+.5f"%(s*g),"K/J measured",' '.join('%.4f'%x for x in o),"| erfc formula",' '.join('%.4f'%(.5*erfc(-s*sqrt(n*max(g,0)))) for n in ns),"| |R_phi-1|",' '.join('%.4f'%x for x in z),flush=True)
