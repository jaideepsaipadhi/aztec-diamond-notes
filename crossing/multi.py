"""PREDICTION: k black dents on top, k white on the left, every s_w < every s_b: shift = sum s_w - sum s_b.  k=2, |R_phi| = |det K_phi^-1(b_i,w_j)/det K_0^-1(b_i,w_j)|, no free parameter."""
import numpy as np,json,sys,itertools
from concurrent.futures import ProcessPoolExecutor
from flint import acb,arb,ctx
import hp
from fock import *
from aztec import P,rate
from shift import G
S=[((1/2,3/4),(1/2,5/8)),((3/8,5/8),(5/8,3/4)),((5/8,3/4),(3/8,1/2))]
ps=sorted({p for a,_ in S for p in a}); rs=sorted({r for _,b in S for r in b}); hp.C[:]=list(itertools.product(ps,rs))
def pred(k,s):
    f=F(*P[k]); sb=[rate(f,p,.5)['sb'] for p in s[0]]; sw=[rate(f,.5,r)['sw'] for r in s[1]]; z=-f.t; d=sum(sw)-sum(sb); return d,max(sw)<min(sb),[G(z+d,2*np.pi*m/7,f.T)/G(z,2*np.pi*m/7,f.T) for m in (1,2,3)]
if __name__=='__main__':
    if sys.argv[1]=='pre':
        o={}
        for k in P:
            for s in S: d,ok,g=pred(k,s); o[k+str(s)]=dict(shift=round(float(d),4),uncrossed=bool(ok),absR=[round(float(abs(x)),5) for x in g]); print(k,s,o[k+str(s)])
        json.dump(o,open('prereg_multi.json','w'),indent=0)
    else:
        ns=(32,64,128); J=[(k,n,m) for n in ns for k in P for m in range(4)]
        with ProcessPoolExecutor(2) as ex: V=dict(zip(J,ex.map(hp.solve,J)))
        ctx.prec=130; c=lambda q:acb(arb(q[0]),arb(q[1]))
        for k in P:
            for s in S:
                d,ok,g=pred(k,s); print(k,s,"shift %.4f pred |R|"%d,' '.join('%.4f'%abs(x) for x in g))
                for n in ns:
                    D=[]
                    for m in range(4): e=lambda i,j:c(V[k,n,m][hp.C.index((s[0][i],s[1][j]))]); D.append(e(0,0)*e(1,1)-e(0,1)*e(1,0))
                    r=np.array([complex(D[m]/D[0]) for m in (1,2,3)]); ph=2*np.pi*np.arange(1,4)/7; mis,mm=min((max(abs(r-np.exp(1j*q*ph)*np.conj(g))),q) for q in range(-3,4)); print("   n %3d |R| %s  complex misfit %.4f m %d"%(n,' '.join('%.4f'%abs(x) for x in r),mis,mm),flush=True)
