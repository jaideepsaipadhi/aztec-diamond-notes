"""Exact distribution of an integer height functional S = sum_v c(v) n(v) on the hexagon, via its characteristic
function E[exp(i θ S)] = det M(θ)/det M(0) (LGV with tilted step weights), complex ball arithmetic, then inverse DFT."""
import numpy as np, sys, cmath
from flint import acb, arb, acb_mat, ctx
def detM(a,b,c,wh,wv,cfun,theta):
    W=b+c; M=acb_mat(a,a); ph={}
    for i in range(a):
        val={(0,i):acb(1)}
        for x in range(1,W+1):
            for y in range(i,min(c+a-1,i+x)+1):
                v=acb(0)
                if (x-1,y) in val: v+=val[(x-1,y)]*arb(wh[(x-1)%3][y%3])
                if (x-1,y-1) in val: v+=val[(x-1,y-1)]*arb(wv[(x-1)%3][(y-1)%3])
                cv=cfun(x,y)
                if cv:
                    if cv not in ph: ph[cv]=acb(0,theta*cv).exp()
                    v*=ph[cv]
                val[(x,y)]=v
        for j in range(a): M[i,j]=val.get((W,c+j),acb(0))
    return M.det()
def pmf(a,b,c,wh,wv,cfun,K=64,center=0):
    ctx.prec=max(2000,40*(a+b+c))
    Z0=detM(a,b,c,wh,wv,cfun,0.0)
    phi=[]
    for k in range(K):
        th=2*np.pi*k/K
        r=detM(a,b,c,wh,wv,cfun,th)/Z0*acb(0,-th*center).exp()
        phi.append(complex(r.real.mid(),r.imag.mid()))
    p=np.real(np.fft.fft(phi))/K       # p[m] = P(S - center ≡ m mod K)
    return p
