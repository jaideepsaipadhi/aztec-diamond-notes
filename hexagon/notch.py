"""Notched hexagon: starts (0,i), i<a; ends (W, c+j) for j<a-k and (W, c+j+d) for j>=a-k.  Exact pmf of the window functional."""
import numpy as np, sys
from flint import acb, arb, acb_mat, ctx
W_,a,b,c,k,d=sys.argv[1],*map(int,sys.argv[2:7]); X0,Y0=51,51
wh,wv=np.load(W_)
W=b+c; ends=[c+j for j in range(a-k)]+[c+j+d for j in range(a-k,a)]; ymax=max(ends)
blk=set((X0+i,Y0+j) for i in range(9) for j in range(9))
cf=lambda X,Y: sum(1 for (p,q) in blk if X==p and Y<q)
def detM(theta):
    M=acb_mat(a,a); ph={}
    for i in range(a):
        val={(0,i):acb(1)}
        for x in range(1,W+1):
            for y in range(i,min(ymax,i+x)+1):
                v=acb(0)
                if (x-1,y) in val: v+=val[(x-1,y)]*arb(wh[(x-1)%3][y%3])
                if (x-1,y-1) in val: v+=val[(x-1,y-1)]*arb(wv[(x-1)%3][(y-1)%3])
                cv=cf(x,y)
                if cv:
                    if cv not in ph: ph[cv]=acb(0,theta*cv).exp()
                    v*=ph[cv]
                val[(x,y)]=v
        for j in range(a): M[i,j]=val.get((W,ends[j]),acb(0))
    return M.det()
K=243; center=int(round(81*(-(X0+4)/3+2*(Y0+4)/3)))
ctx.prec=max(2000,40*(a+b+c+d))
Z0=detM(0.0); phi=[]
for kk in range(K):
    th=2*np.pi*kk/K; r=detM(th)/Z0*acb(0,-th*center).exp(); phi.append(complex(r.real.mid(),r.imag.mid()))
p=np.real(np.fft.fft(phi))/K
for m in range(K): print(m, repr(float(p[m])))
