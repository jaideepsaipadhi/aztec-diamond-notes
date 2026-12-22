"""PREDICTIONS. (M) mixed dents: matching of crossed pairs maximising sum r_ij; unmatched dents give shift sum s_w - sum s_b. (T) K^-1/J -> 1/2 erfc(-sqrt(n r)) near tangency, 1/2 at tangency.
(B) crossed dents: q(f) decays for f in the liquid region on the corner side."""
import numpy as np,json,sys,itertools
from math import erfc,sqrt
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,arb_mat,acb_mat,ctx
from scipy.optimize import brentq
import hp
from fock import *
from aztec import P,rate
from shift import G
from jcheck import Jhp
S=[((1/8,5/8),(1/8,5/8)),((1/8,1/4),(1/8,5/8)),((1/8,3/8),(1/4,3/8)),((1/8,3/8,3/4),(1/8,3/8,1/2))]
ps=sorted({p for a,_ in S for p in a}); rs=sorted({r for _,b in S for r in b}); hp.C[:]=list(itertools.product(ps,rs))
def rule(f,s):
    k=len(s[0]); r=np.array([[rate(f,p,q)['rate'] if rate(f,p,q)['direct'] else 0. for q in s[1]] for p in s[0]]); best=max(itertools.permutations(range(k)),key=lambda q:sum(r[i,q[i]] for i in range(k))); M=[(i,best[i]) for i in range(k) if r[i,best[i]]>0]
    vals=sorted({round(sum(r[i,q[i]] for i in range(k)),9) for q in itertools.permutations(range(k))}); mi={i for i,_ in M}; mj={j for _,j in M}
    d=sum(rate(f,.5,s[1][j])['sw'] for j in range(k) if j not in mj)-sum(rate(f,s[0][i],.5)['sb'] for i in range(k) if i not in mi); return M,float(d),(vals[-1]-vals[-2] if len(vals)>1 else 0)
def g(f,d): z=-f.t; return np.array([G(z+d,2*np.pi*m/7,f.T)/G(z,2*np.pi*m/7,f.T) for m in (1,2,3)])
def Tt(p,r): return brentq(lambda T:(lambda R:R['sb']-R['sw'])(rate(F(T,(0.,.25,.5,.75),.1),p,r)),.2,.95)
if __name__=='__main__':
    if sys.argv[1]=='pre':
        o={}
        for k in P:
            for s in S: M,d,gap=rule(F(*P[k]),s); o[k+str(s)]=dict(matched=[(s[0][i],s[1][j]) for i,j in M],shift=round(d,4),margin=round(gap,4),absR=[round(float(abs(x)),4) for x in g(F(*P[k]),d)]); print(k,s,o[k+str(s)])
        for p,r in ((3/8,1/4),(1/4,3/8)):
            try: o['tangency %g %g'%(p,r)]=dict(T=Tt(p,r),ratio=.5); print('tangency',p,r,o['tangency %g %g'%(p,r)])
            except ValueError as e: print('no tangency',p,r,[ (T,rate(F(T,(0.,.25,.5,.75),.1),p,r)['sb']-rate(F(T,(0.,.25,.5,.75),.1),p,r)['sw']) for T in (.2,.5,1,2)])
        json.dump(o,open('prereg_mixed.json','w'),indent=0,default=float)
    else:
        ns=(32,64,128); J=[(k,n,m) for n in ns for k in P for m in range(4)]
        with ProcessPoolExecutor(2) as ex: V=dict(zip(J,ex.map(hp.solve,J)))
        ctx.prec=200; c=lambda q:acb(arb(q[0]),arb(q[1]))
        for k in P:
            for s in S:
                M,d,gap=rule(F(*P[k]),s); pr=g(F(*P[k]),d); print(k,s,"matched",[(s[0][i],s[1][j]) for i,j in M],"shift %.4f margin %.3f pred |R|"%(d,gap),' '.join('%.4f'%abs(x) for x in pr))
                for n in ns:
                    D=[acb_mat([[c(V[k,n,m][hp.C.index((p,r))]) for r in s[1]] for p in s[0]]).det() for m in range(4)]; r=np.array([complex(D[m]/D[0]) for m in (1,2,3)]); ph=2*np.pi*np.arange(1,4)/7
                    mis,mm=min((max(abs(r-np.exp(1j*q*ph)*np.conj(pr))),q) for q in range(-3,4)); print("   n %3d |R| %s  misfit %.4f m %d"%(n,' '.join('%.4f'%abs(x) for x in r),mis,mm),flush=True)
